"""P16298. Optional neuronal phospho-DARPP-32 pulse.

PMID 19154138 compares calcineurin A isoforms in heterodimers.
UniProt reports beta Km 0.70 micromolar on DARPP-32 and 0.69 on NFATC1.
Use the same low-load scale as l02_akap5 NFAT, without converting
amounts to concentration or inferring equal kcat from similar Km.
Reuse mobile PPP3CB-PPP3R1 after calcium/calmodulin activation.
PMID 7708705 (purified proteins and brain slices) supports Thr34
dephosphorylation and PP1 inhibition. Exclude the Ser137-protected form.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_akap5 import mobile
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DarppRelease(Component):
    source = (
        "Assume calcineurin acts on free pThr34 DARPP-32. One "
        "phosphorylated inhibitor occupies one PP1 catalytic unit "
        "for 2 T on average with 1 T capture at unit input. "
        "After dissociation, dephosphorylation limits rebinding "
        "and leaves PP1 available to SHOC2 and PNUTS. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pp1: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    reset = cycle(
        rate=hydrolysis * enzyme * inhibitor,
        per_cycle=[move(1, inhibitor, inactive), form(1, pi)],
        publish_extent=True,
    )
    inhibit = cycle(
        rate=capture * inhibitor * pp1,
        per_cycle=[spend(1, inhibitor), move(1, pp1, bound)],
    )
    release = cycle(
        rate=off * bound,
        per_cycle=[form(1, inhibitor), move(1, bound, pp1)],
    )


phospho = cell.stock(cytosol, "darpp32_pt34", U)
plain = cell.stock(cytosol, "darpp32_t34", U)
bound = cell.stock(cytosol, "ppp1ca_darpp32_pt34", U)
reaction = DarppRelease(
    enzyme=mobile, inhibitor=phospho, inactive=plain, pi=phosphate_c, pp1=ppp1ca, bound=bound,
)
parts: tuple[Component, ...] = (reaction, Access(pool=phospho).named("darpp32_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (phospho, plain, bound)}

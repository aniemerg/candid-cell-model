"""At equal total TH1 compare DDC substrate delivery and BH4 use
across active ERK2 pulses. Count one phosphate per marked chain
and one carbinolamine per DOPA through either enzyme state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_dusp7 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_th import enzyme, l_tyr, bh4, oxygen, dopa, carbinolamine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxylaseMark(Component):
    source = (
        "OmniPath P05019-P07101 PMID 28611445 rat hypothalamic "
        "IGF-I response. Select ERK2 as a candidate downstream kinase "
        "from PMID 1347949, independent of upstream stimulus. Restrict "
        "to human TH1 Ser31. Test a twofold lower BH4 half-response "
        "by analogy to TH3 direction in doi:10.1111/j.1471-4159.2004."
        "02797.x. Keep l11_th tyrosine, oxygen and turnover scales. "
        "Assume unit mark transfer, 2 T phosphatase delay, buffered "
        "water and 2/T access. Free TH turnover resumes after reset."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(basal, capacity=limit * basal, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * basal * atp,
                 per_cycle=[move(1, basal, marked), move(1, atp, adp)])
    erase = cycle(rate=removal * marked, per_cycle=[move(1, marked, basal), form(1, pi)])
    hydroxylate = cycle(
        rate=turnover * marked * tyr / (0.051 * U + tyr)
        * reduced / (half + reduced) * gas / (1 * U + gas),
        per_cycle=[move(1, tyr, product), move(1, reduced, spent), spend(1, gas)],
        publish_extent=True,
    )


marked = cell.stock(cytosol, "th1_ps31", U)
parts: tuple[Component, ...] = (
    HydroxylaseMark(kinase=active, basal=enzyme, marked=marked, atp=atp_c, adp=adp_c,
                    pi=phosphate_c, tyr=l_tyr, reduced=bh4, gas=oxygen, product=dopa, spent=carbinolamine),
)
start: dict[Stock, Quantity] = {marked: 0 * U}

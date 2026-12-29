"""At matched ACY1 acetate, compare ACOT12 return of CoA with no
free CoA. ATP spending and PPi release can precede NAA80 donor supply
by at most one equivalent per site. Include occupied ACSS2 in adenylate,
acetyl and enzyme totals. No trafficking from nuclear ACSS2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CytosolicAcetateActivation(Component):
    source = (
        "Q9NR19 human cytosolic monomer PMID 10843999. Resolve "
        "MAR04097 into enzyme-retained adenylation and MAR04108 "
        "CoA transfer. Assume 1 U half scales, buffered Mg and H+. "
        "At unit inputs 1.8/T gives loading 0.45/T and transfer 0.9/T, "
        "retaining 0.3/T steady turnover per site before degradation."
    )
    monomer: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1.8 / T, nonnegative=True)
    adenylate = cycle(
        rate=turnover * monomer * acid / (acid + 1 * U) * atp / (atp + 1 * U),
        per_cycle=[move(1, monomer, loaded), spend(1, acid), spend(1, atp), form(1, ppi)],
        publish_extent=True,
    )
    ligate = cycle(
        rate=turnover * loaded * free / (free + 1 * U),
        per_cycle=[move(1, loaded, monomer), move(1, free, acetyl), form(1, amp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "cytosolic_active_acss2", U)
loaded = cell.stock(cytosol, "acss2_bound_acetyl_adenylate", U)
reaction = CytosolicAcetateActivation(
    monomer=active, loaded=loaded, acid=acetate, free=coa, acetyl=donor, atp=atp_c, amp=amp, ppi=ppi,
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=active).named("cytosolic_acss2_access"),
    degradation(active, 0.1 / T, source="Finite cohort. Borrow nuclear 10 T lifetime, protect bound intermediate."),
)
start: dict[Stock, Quantity] = {active: 1 * U, loaded: 0 * U}

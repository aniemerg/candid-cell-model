"""At matched nuclear ERK2 input, increasing DUSP5 can reduce active
ERK2 yet delay return of inactive kinase to cytosolic MEK. Count one
DUSP5 and one ERK2 in each anchor. Return both partners intact, with
two soluble phosphates released only on initial inactivation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_dusp1 import marked, plain
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearErkAnchor(Component):
    source = (
        "Q16690 PMID 15713638 DUSP5 inactivation and nuclear anchoring "
        "of ERK2. Assume a processive two-mark reset on encounter with "
        "active kinase and retention of product, using l12_dusp1 reset "
        "scale. Ignore rebinding. Choose 2 T residence, twice free "
        "export time. Buffer water and exchange phosphate rapidly."
    )
    enzyme: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    reset = cycle(
        rate=activity * enzyme * kinase,
        per_cycle=[spend(1, enzyme), spend(1, kinase), form(1, anchor), form(2, pi)],
        publish_extent=True,
    )
    release = cycle(rate=escape * anchor,
                    per_cycle=[spend(1, anchor), form(1, enzyme), form(1, plain)],
                    publish_extent=True)


active = cell.stock(nucleus, "available_dusp5", U)
anchor = cell.stock(nucleus, "dusp5_inactive_erk2", U)
route = NuclearErkAnchor(enzyme=active, kinase=marked, anchor=anchor, plain=plain, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("dusp5_access"),
    synthesis(active, 0 * U / T, source="Optional preinduced nuclear DUSP5."),
    degradation(active, 0.1 / T, source="Borrow DUSP1 free lifetime, assume protection while bound."),
)
start: dict[Stock, Quantity] = {active: 0 * U, anchor: 0 * U}

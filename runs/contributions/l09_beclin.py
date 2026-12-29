"""Reactome R-HSA-5678313, PMID 20921139. BECN1, PIK3C3, PIK3R4
and ATG14 are the same initiation unit tracked in l09_ulk and
l09_pi3p. Use one preassembled unit per occupied AMBRA1 anchor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_dynll import bound
from runs.contributions.l09_ulk import site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BeclinRetention(Component):
    source = (
        "R-HSA-5678313. Assume only unprimed complexes bind. While "
        "anchored, the unit is unavailable for basal ULK1 priming. "
        "Borrow the 1 T unit-input capture and 2 T basal residence "
        "from the dynein light chain interaction."
    )
    anchor: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=association * anchor * complex_pool,
                    per_cycle=[spend(1, anchor), spend(1, complex_pool), form(1, tethered)])
    detach = cycle(rate=release * tethered,
                   per_cycle=[spend(1, tethered), form(1, anchor), form(1, complex_pool)])


tethered = cell.stock(cytosol, "dynll_ambra1_beclin_atg14", U)
retention = BeclinRetention(anchor=bound, complex_pool=site, tethered=tethered)
parts: tuple[Component, ...] = (
    retention, Access(pool=bound).named("dynll_ambra1_access"),
    Access(pool=site).named("beclin_atg14_access"),
)
# Add tethered to both the light-chain anchor and Beclin site totals.
# With a site pulse, binding competes with priming upstream of PI3P.
start: dict[Stock, Quantity] = {tethered: 0 * U}

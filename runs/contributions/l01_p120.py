"""Recruit p120 to surface CDH1:CTNNB1 delivered by Golgi processing.

Restrict the l01_cdh1_actin tracer to p120-positive junctional sites
in this scenario. Count one p120 in each of sites, docked, weak and
strong, including any preloaded cohort. Compare CTNNA1 recruitment and
ADAM10 cleavage with or without free p120 at matched Golgi delivery.
The l12_cdh1_cleavage rule allocates the mobile pair across its uses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cdh1_actin import sites
from runs.contributions.l06_ank3 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class P120Retention(Component):
    source = (
        "R-HSA-419002 beta-catenin branch. PMID 14610055 supports "
        "p120-dependent cadherin stabilization at the cell surface. "
        "Use a limiting case of temporary partition from shedding and "
        "ANK3 capture, without inferring mutually exclusive binding sites. "
        "Assume one p120 per tail, release after alpha-catenin departure, "
        "and l06_ank3 capture and anchored residence scales of 1 T at "
        "unit partner and 4 T. Stable proteins for this pulse."
    )
    mobile: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(junction, capacity=ceiling * junction, grant=proportional)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.25 / T, nonnegative=True)
    retain = cycle(rate=on_rate * mobile * adaptor,
                   per_cycle=[spend(1, adaptor), move(1, mobile, junction)], publish_extent=True)
    release = cycle(rate=off_rate * junction,
                    per_cycle=[form(1, adaptor), move(1, junction, mobile)])


p120 = cell.stock(cytosol, "free_ctnnd1", U)
route = P120Retention(mobile=pair, adaptor=p120, junction=sites)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {p120: 0 * U}

"""In a muscle pulse compare AHNAK occupancy and late endosome
arrival as CAV3 and TRIM72 rise. Sum both free surface domains,
AHNAK-bound, platform, capped and late states for total dysferlin.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_capn3 import dysferlin as available
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dysf import dysferlin as surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceTransit(Component):
    source = (
        "O75923 PMID 18096699 caveolin-dependent surface retention, "
        "PMID 26707827 transit to Rab7-positive late endosomes. Interpret "
        "AHNAK-accessible and CAV3-accessible free cohorts as adjoining "
        "sarcolemmal domains. Assume equal partition and 1 T mixing. "
        "Only unoccupied CAV3-domain DYSF internalizes here. Assume "
        "4 T mean uptake including endosomal transit, slower than mixing. "
        "Stop before recycling or turnover. Hepatocyte 59.721/55.878 h "
        "half-lives PMID 29449567 Data 2 row 5786 do not set muscle rates."
    )
    lateral: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    mixing = parameter(1 / T, nonnegative=True)
    uptake = parameter(0.25 / T, nonnegative=True)
    enter = flow(source=lateral, target=surface, rate=mixing * lateral)
    leave = flow(source=surface, target=lateral, rate=mixing * surface)
    internalize = flow(source=surface, target=late, rate=uptake * surface, publish_total=True)


late = cell.stock(cytosol, "late_endosome_dysf", U)
parts: tuple[Component, ...] = (
    SurfaceTransit(lateral=available, surface=surface, late=late),
    Access(pool=available).named("ahnak_domain_dysf_access"),
    Access(pool=surface).named("cav3_domain_dysf_access"),
)
start: dict[Stock, Quantity] = {late: 0 * U}

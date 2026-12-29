"""O00399, PMID 23455152, mitotic dynactin p27 Thr186 marking
creates a PLK1 docking site. Replace generic l09_klhl22 site input
with marked KMN coronae in this comparison. Count free and PLK1-bound
sites in KMN, dynactin and phosphate totals. Compare gravin occupancy
and CENPE access with different cyclin B1:CDK1 availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_knl import kmn
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_klhl22 import site
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c


class DynactinPriming(Component):
    source = (
        "Assume one p27 per KMN-associated dynactin. Borrow gravin "
        "1 T unit priming and 2 T effective phosphatase reset with "
        "buffered water. Require PLK1 release before reset and subsequent "
        "corona clearance. Omit direct generic site input in this pulse."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=activity * kinase * plain * atp,
                  per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=off * marked, per_cycle=[move(1, marked, plain), form(1, pi)])


parts: tuple[Component, ...] = (
    Access(pool=site).named("plk1_corona_site_access"),
    DynactinPriming(kinase=pair, plain=kmn, marked=site, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {}

"""R-HSA-9761474 PMID 25466890. Select Q4VCS5 isoform p80
on the cytosolic face of p120-positive CDH11. Reactome retains
one CTNNB1 in the product. The contacts are distinct but compatible
co-occupancy is uncertain. Assume it for this encounter. Use a
short residence window without additional tail remodeling.

At matched beta_site vary free p80 and compare alpha-catenin
capture and ANGPTL4-induced beta release. Each held site counts
one molecule each of CDH11, CTNND1, CTNNB1 and p80. Availability
changes reflect temporary retention, with no migration readout.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cdh11_alpha import beta_site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class P80Retention(Component):
    source = "Use CDH11 alpha recruitment rates as a reversible reference. Assume stable mobile p80 pulse."
    mobile: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    capture = parameter(0.3 / (U * T), nonnegative=True)
    off = parameter(0.3 / T, nonnegative=True)
    bind = cycle(rate=capture * mobile * tail,
                 per_cycle=[move(1, tail, retained), spend(1, mobile)], publish_extent=True)
    release = cycle(rate=off * retained, per_cycle=[move(1, retained, tail), form(1, mobile)])


free = cell.stock(cytosol, "mobile_amot_p80", U)
held = cell.stock(cytosol, "cdh11_p120_ctnnb1_amot_p80", U)
parts: tuple[Component, ...] = (
    P80Retention(mobile=free, tail=beta_site, retained=held),
    # Owner policy: the CDH11 tail here and ARHGAP17 docking (l06_arhgap17) both take mobile AMOT.
    Access(pool=free).named("mobile_amot_p80_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

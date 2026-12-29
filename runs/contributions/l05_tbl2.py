"""Optional ER retention of eIF2 via its alpha subunit.

Q9Y4P3 GO:0031369 and GO:0005783. Immunoprecipitation experiments
(PMID 25393282) support TBL2 association with eIF2 alpha. They do
not establish sequestration of the intact ready trimer. Test that
limiting case: count one ready factor per occupied cytosolic-facing
ER site, unavailable until release. No inferred phosphorylation or
stress-dependent change to global translation. Closed binding cohort.

Supply e.g. 0.125 U sites to match the initial eIF2 pool. Assume 1/T
capture per factor at this site amount and 1 T residence, comparable
to exchange. Include bound in both the TBL2 and eIF2 inventories.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l05_exchange import ready


class TBL2Binding(Component):
    source = "PMID 25393282. One reversible contact with an intact eIF2 equivalent."
    sites: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(8 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=association * sites * ready,
        per_cycle=[spend(1, sites), spend(1, ready), form(1, bound)], publish_extent=True,
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, sites), form(1, ready)], publish_extent=True,
    )


sites = cell.stock(cytosol, "er_tbl2_sites", U)
bound = cell.stock(cytosol, "er_tbl2_eif2", U)
binding = TBL2Binding(sites=sites, ready=ready, bound=bound)
parts: tuple[Component, ...] = (binding,)
start: dict[Stock, Quantity] = {sites: 0 * U, bound: 0 * U}

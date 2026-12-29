"""Optional mitotic cohort after nuclear envelope breakdown, in cytosolic U.

Count one corona-positive site per assumed MIS12:NDC80 module, not chromosomes.
Supply sites to follow a pulse through dynactin recruitment and attachment.
Total site units = sites + corona + kmn + attached + bypass. Both corona
and kmn hold one shared dynactin, kmn and attached also hold one CPX-5644.
Assume stable assemblies over one 4 T interval. No preloaded mitotic sites
in the default cell. Background abundance and cell cycle phase are unknown.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dynactin import dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoronaLoading(Component):
    source = (
        "PMC10168246 Fig 4, kinetochore p150 in prometaphase cells. "
        "Follow only the dynactin-positive route, pooling CENP-E and Spindly "
        "recruitment. Assume a 1 T capture time at 1 U dynactin. Allow twice "
        "that throughput to compete with BICD2 assembly at unit inputs."
    )
    sites: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(
        rate=capture * sites * scaffold,
        per_cycle=[spend(1, sites), spend(1, scaffold), form(1, loaded)],
    )


class KinetochoreCapture(Component):
    source = (
        "R03 CPX-5644 Description (inferred), leave both (0) multiplicities "
        "unknown. PMID 28012276 reconstituted human CENP-C recruitment of "
        "one MIS12:NDC80 and additional direct NDC80 sites on CENP-T. "
        "Assume one KNL1 complex per MIS12 module. Allow slow capture via "
        "other NDC80 sites on the same kinetochore. PMC5379962 Fig 1 "
        "motivates stripping after attachment. Lump stripping and dynactin "
        "return, with spindle ends, dynein transit and ATP implicit."
    )
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    knl: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    bypass: Stock = reads_amount(U)
    # Assume capture and KMN engagement each take 1 T at unit inputs.
    # Slow route averages a full 4 T comparison. No measured time mapping.
    association = parameter(1 / (U * T), nonnegative=True)
    engagement = parameter(1 / T, nonnegative=True)
    alternative = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    assemble = cycle(
        rate=association * loaded * knl,
        per_cycle=[spend(1, loaded), spend(1, knl), form(1, assembled)],
    )
    engage = cycle(
        rate=engagement * assembled,
        per_cycle=[spend(1, assembled), form(1, attached), form(1, scaffold)],
    )
    other = cycle(
        rate=alternative * loaded,
        per_cycle=[spend(1, loaded), form(1, bypass), form(1, scaffold)],
    )


sites = cell.stock(cytosol, "mis12_ndc80_sites", U)
knl = cell.stock(cytosol, "cpx5644_available", U)
corona = cell.stock(cytosol, "mis12_corona_dynactin", U)
kmn = cell.stock(cytosol, "kmn_corona_dynactin", U)
attached = cell.stock(cytosol, "kmn_engaged", U)
bypass = cell.stock(cytosol, "alternative_engaged_sites", U)
loading = CoronaLoading(sites=sites, scaffold=dynactin, loaded=corona)
capture = KinetochoreCapture(
    scaffold=dynactin, loaded=corona, knl=knl, assembled=kmn, attached=attached, bypass=bypass,
)
# l01_rzz docks RZZ on bare sites beside corona loading.
parts: tuple[Component, ...] = (
    loading, capture, Access(pool=sites).named("mis12_ndc80_sites_access"),
)
# Synthetic unit KNL1 capacity available when sites are supplied.
start: dict[Stock, Quantity] = {
    sites: 0 * U, knl: 1 * U, corona: 0 * U, kmn: 0 * U, attached: 0 * U, bypass: 0 * U,
}

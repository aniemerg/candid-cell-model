"""A second fibrillin-1 reporter resolves partial overlap of POGLUT2 and 3.

Q6UW63 RHEA:58116, PMIDs 30127001 and 34411563. Use an EGF6-like
site favored by POGLUT2 (PMC12136789, wild-type comparison). Keep
the original POGLUT3-only unmodified cohort distinct. Pool after
modification in the same ER exit route. Do not feed this glycan to
GXYLT1. The measured secretion effect concerns a multisite reporter.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l02_uggt2 import donor, udp
from runs.contributions.l11_poglut3 import active as poglut3, modified, released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FibrillinSiteChoice(Component):
    source = (
        "Match l11_poglut3 preferred transfer and basal release rates. "
        "Hypothesize half as much transfer per unit POGLUT3 on this "
        "site. Permit both reference demands and basal export at 2/T."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    residual = parameter(0.5, nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    preferred = cycle(rate=activity * first * site * sugar,
                      per_cycle=[move(1, site, modified), move(1, sugar, udp)], publish_extent=True)
    alternate = cycle(rate=residual * activity * second * site * sugar,
                      per_cycle=[move(1, site, modified), move(1, sugar, udp)], publish_extent=True)
    escape = flow(source=site, target=released, rate=basal * site)


active = cell.stock(cytosol, "er_poglut2", U)
site = cell.stock(cytosol, "er_fbn1_egf6_reporter", U)
route = FibrillinSiteChoice(first=active, second=poglut3, site=site, modified=modified,
                            released=released, sugar=donor, udp=udp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume balanced ER insertion at 1 U."),
    degradation(active, 0.1 / T, source="Borrow POGLUT3 10 T residence."),
)
# Compare secreted modified reporter under equal UDP-glucose loads as
# POGLUT2 varies. Add site to l11_poglut3's four-state reporter count.
start: dict[Stock, Quantity] = {active: 1 * U, site: 0 * U}

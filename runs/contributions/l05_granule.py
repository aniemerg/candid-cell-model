"""A finite G3BP1 pool can temporarily retain waiting small subunits.

R03 CPX-21432 Complex properties (ECO:0000353) describes G3BP1 contact
with 40S and CAPRIN1 association. Assume only waiting capacity participates
and its partner large subunit remains reserved. A held unit tracks contact,
not a whole granule. The one-site approximation, reversibility and rates
are synthetic. No 40S stoichiometry is inferred from the complex roster.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l05_readiness import waiting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleContact(Component):
    source = "CPX-21432 Complex properties. Pool CAPRIN1 recruitment into capture."
    sites: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1.5 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(sites, capacity=ceiling * sites, grant=proportional)
    retain = cycle(
        rate=capture * sites * waiting,
        per_cycle=[spend(1, waiting), spend(1, sites), form(1, held)],
        publish_extent=True,
    )
    return_to_pool = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, sites), form(1, waiting)],
        publish_extent=True,
    )


sites = cell.stock(cytosol, "g3bp1_accessible", U)
held = cell.stock(cytosol, "g3bp1_40s_contact", U)
contact = GranuleContact(sites=sites, waiting=waiting, held=held)
parts: tuple[Component, ...] = (contact,)
# No granule challenge in the baseline. Supply accessible sites in comparisons.
start: dict[Stock, Quantity] = {sites: 0 * U, held: 0 * U}

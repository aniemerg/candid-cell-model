"""Optional neuronal surface pulse. Track ASTN1 availability, not migration.

Preload surface with 1 U. Endosomal, free and contact-bound amounts sum
to the pulse. Contact sites count accessible external CDH2 equivalents,
a boundary condition on this cell. Neglect protein turnover during cycling.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l11_dab2 import pit
from runs.contributions.l11_recycling import EndocyticRecycling
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AstnTraffic(Component):
    source = (
        "R03 O14525 rows 20916-17 and 20921 (IEA), 901340 (IBA). "
        "PMID 20573900, ASTN2-dependent ASTN1 trafficking in cerebellar "
        "neurons. PMID 30262652, CDH2 interaction and adhesion in mouse "
        "cerebellar studies. Assume contacts protect ASTN1 from uptake. "
        "Use pit-associated DAB2 as a proxy for coated pit availability "
        "without claiming direct recognition. Pool ASTN2 and cis contacts. "
        "Borrow l08_ldlr unit-input uptake and binding hazards, two-T "
        "residence and one-pass-per-T ceiling. All transfers illustrative."
    )
    pits: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    contacts: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(exposed, capacity=ceiling * exposed, grant=proportional)
    enter = flow(source=exposed, target=inside, rate=uptake * pits * exposed, publish_total=True)
    bind = cycle(
        rate=binding * sites * exposed,
        per_cycle=[spend(1, exposed), spend(1, sites), form(1, contacts)],
    )
    detach = cycle(
        rate=release * contacts,
        per_cycle=[spend(1, contacts), form(1, exposed), form(1, sites)],
    )


surface = cell.stock(cytosol, "astn1_exposed", U)
internal = cell.stock(cytosol, "astn1_endosomal", U)
available = cell.stock(cytosol, "external_cdh2_sites", U)
engaged = cell.stock(cytosol, "astn1_cdh2_contacts", U)
traffic = AstnTraffic(pits=pit, exposed=surface, inside=internal, sites=available, contacts=engaged)
recycling = EndocyticRecycling(inside=internal, exposed=surface).named("astn1_return")
parts: tuple[Component, ...] = (traffic, recycling)
start: dict[Stock, Quantity] = {surface: 0 * U, internal: 0 * U, available: 1 * U, engaged: 0 * U}

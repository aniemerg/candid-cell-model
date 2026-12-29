"""Q8TER0. PMID 39713860 supports SNED1 adhesion via alpha5beta1
and alphaVbeta3. In this adhesion pulse assign the l12_krit1 beta1
cohort to alpha5 as for fibrillin. Omit incompatible alpha assignments.
Assume one exposed contact per secreted molecule with exclusive
occupancy by either talin-bound receptor. No direct Notch action.

At matched SNED1 and beta3 vary beta1 supply. Compare tenascin
occupancy and beta1 return to uptake. Count one site and one talin
per adhesion, plus the indicated receptor. Include both adhesions
and all earlier secretory stages in SNED1, loaded only in coat totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col24a1 import TypeXXIVContact
from runs.contributions.l02_tenascin import engaged
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_krit1 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SnedContact(TypeXXIVContact):
    source = "Assume equal 1/(U T) association and 2 T residence, borrowing tenascin scales."


class MatrixAccess(Component):
    source = (
        "Assume export-ready ER cargo and generic COPII delays as "
        "for collagen XXIV with immediate exposure after secretion. "
        "Allow both receptor demands at 1 U each."
    )
    site: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)


er, loaded, transit, golgi, site, beta1, beta3 = states = tuple(
    cell.stock(cytosol, "sned1_" + name, U) for name in (
        "er", "copii", "outbound", "golgi", "matrix", "alpha5_beta1_talin", "alphav_beta3_talin",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("sned1_exit"),
    SurfaceDelivery(arrived=golgi, exposed=site).named("sned1_deposit"),
    MatrixAccess(site=site),
    SnedContact(matrix=site, receptor=attached, associated=beta1).named("sned1_beta1"),
    SnedContact(matrix=site, receptor=engaged, associated=beta3).named("sned1_beta3"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

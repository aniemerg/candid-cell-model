"""R-HSA-8944257 Q17RW2. PMC3492790 reports beta3 association
in mouse preosteoblasts. Conditional human osteoblast approximation:
track one homotrimer per available alphaVbeta3-talin complex.
The alpha partner, occupancy stoichiometry and local deposition are
assumptions. Association can be indirect. Omit downstream signaling.

Compare tenascin contact at fixed beta3 and talin input. Both retain
the same engaged receptors. Count three chains per occupied site and
one receptor and talin in each competing adhesion. Use the shared
tenascin receptor allocation. No basal collagen XXIV assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_tenascin import engaged
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXXIVTrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944257. Borrow 1 U/T at 3 U processed chains, folding and maturation lumped."


class TypeXXIVContact(Component):
    source = "PMC3492790. Assume tenascin 1/(U T) contact rate and 2 T residence for comparison."
    matrix: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * matrix * receptor,
                 per_cycle=[move(1, receptor, associated), spend(1, matrix)], publish_extent=True)
    detach = cycle(rate=release * associated,
                   per_cycle=[move(1, associated, receptor), form(1, matrix)])


chain, folded, loaded, outbound, golgi, site, contact = states = tuple(
    cell.stock(cytosol, "col24a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "matrix", "beta3_contact")
)
parts: tuple[Component, ...] = (
    TypeXXIVTrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xxiv_export"),
    SurfaceDelivery(arrived=golgi, exposed=site).named("type_xxiv_delivery"),
    TypeXXIVContact(matrix=site, receptor=engaged, associated=contact),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

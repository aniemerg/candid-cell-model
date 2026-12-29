"""O15399 RHEA:29671. Optional postsynaptic GluN1/GluN2D cohort.
PMID 27616483 supports human receptor function. PMC3476637 shows
GluN1 splice dependence. Assume a fixed splice background. Use a
saturated open probability of 0.02 within the 0.01–0.04 range in
the Paoletti et al. 2013 receptor comparison. With assumed 1/T
closure set opening to (0.02 / 0.98)/T. No mapping to dwell times.

At fixed GluN1 and GluN2A pulses compare GluN2A delivery and total
calcium entry with and without GluN2D. Count one GluN1 in each pair
and two in every tetramer from ER to surface. Short stable subunit
pulse without new synthesis or loss. No mixed 2A/2D tetramers.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions import l03_grin1 as shared
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GluN2D(shared.NMDAActivation):
    source = (
        "Borrow GluN2A assembly and ligand occupancy scales. Assume "
        "permissive voltage and Mg relief, inward Ca component only, "
        "equal open-channel transfer at matched bath calcium, and "
        "shared GluN1 access capped at 2/T for both assembly routes."
    )
    opening = parameter((0.02 / 0.98) / T, nonnegative=True)
    _closed = shared.NMDAActivation.shut
    _occupied = shared.NMDAActivation._both
    gate = flow(source=_closed, target=shared.NMDAActivation.conducting,
                rate=opening * _closed * _occupied * _occupied)


two = cell.stock(cytosol, "er_grin2d", U)
pair, er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "glun12d_" + name, U)
    for name in ("pair", "er", "loaded", "outbound", "golgi", "closed", "open")
)
activation = GluN2D(first=shared.one, second=two, dimer=pair, channel=er, shut=closed,
                    conducting=opened, glutamate=shared.outside, glycine=shared.glycine,
                    external=shared.bath, internal=shared.calcium)
export = shared.coat.Budding(cargo=er, capacity=shared.coat.free, loaded=loaded,
                             outbound=outbound, arrived=golgi).named("grin12d_export")
delivery = shared.coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("grin12d_delivery")
parts: tuple[Component, ...] = (
    activation, export, delivery, Access(pool=shared.one).named("grin1_pairing_access"),
)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (two, pair, er, loaded, outbound, golgi, closed, opened)
}

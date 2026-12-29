"""Q14957 RHEA:29671. Optional postsynaptic GluN1/GluN2C.
PMC2614009 recombinant NR1/NR2C single-channel patches gave mean open
probability 0.011 ± 0.002. Use as a proxy at saturating ligands, with
the common 1/T closure hazard. Two GluN1 plus two GluN2C per channel.
No mixed GluN2 tetramers or renewal over this short delivery pulse.

At matched GluN1, compare calcium pump demand and GluN2A delivery
with and without GluN2C. Count one shared GluN1 per pair and two per
receptor, including vesicles. Each calcium entry depletes the bath.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions import l03_grin1 as shared
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GluN2C(shared.NMDAActivation):
    source = (
        "Reuse GluN2A assembly, ligand scales and open Ca transfer. "
        "Assume fixed voltage with permissive Mg relief. GluN1 is "
        "allocated with other GluN2 partners in l08_grin2d."
    )
    opening = parameter((0.011 / 0.989) / T, nonnegative=True)
    _closed = shared.NMDAActivation.shut
    _occupied = shared.NMDAActivation._both
    gate = flow(source=_closed, target=shared.NMDAActivation.conducting,
                rate=opening * _closed * _occupied * _occupied)


two = cell.stock(cytosol, "er_grin2c", U)
pair, er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "glun12c_" + name, U)
    for name in ("pair", "er", "loaded", "outbound", "golgi", "closed", "open")
)
activation = GluN2C(first=shared.one, second=two, dimer=pair, channel=er, shut=closed,
                    conducting=opened, glutamate=shared.outside, glycine=shared.glycine,
                    external=shared.bath, internal=shared.calcium)
export = shared.coat.Budding(cargo=er, capacity=shared.coat.free, loaded=loaded,
                             outbound=outbound, arrived=golgi).named("grin12c_export")
delivery = shared.coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("grin12c_delivery")
parts: tuple[Component, ...] = (
    activation, export, delivery,
    # Completion of a GluN2C receptor here and the cross-pairing of
    # l11b_glun2a2c_triheteromer both draw on the GluN1:GluN2C heterodimer.
    Access(pool=pair).named("glun12c_pair_access"),
)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (two, pair, er, loaded, outbound, golgi, closed, opened)
}

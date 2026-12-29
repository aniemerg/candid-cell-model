"""P22001 isoform 1 RHEA:29463. Optional surface Kv1.3 homotetramers.
PMID 36852591 supports K permeation. doi:10.1152/ajpcell.00438.2003
supports control of slow inactivation by external pore occupancy.
Assume constant extracellular pH and a fixed depolarized window.

Compare Na/K pump recovery and time spent conducting at matched
Kv1.3 delivery with different bath potassium. The model isolates
inactivation feedback at maintained outward drive. Each tetramer
retains four chains across delivery and inactivation and moves only
existing cytosolic K into the bath. No repolarization or renewal.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions import l03_kcna4 as shared
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlowKvInactivation(shared.TransientOutwardCurrent):
    source = (
        "Borrow Kv1.4 assembly, activation and permeability. Assume "
        "a maximal inactivation rate half that of Kv1.4 with another "
        "twofold slowing at the reference 2 U bath K. Neglect K bound "
        "transiently in the sparse pore population."
    )
    inactivation = parameter(1 / T, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    _base = shared.TransientOutwardCurrent
    stop = flow(source=_base.conducting, target=_base.spent,
                rate=inactivation * _base.conducting * half / (half + _base.outside))


single, pair, er, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "kcna3_iso1_" + state, U)
    for state in ("chain", "pair", "er", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
route = SlowKvInactivation(single=single, pair=pair, channel=er, shut=closed, conducting=opened,
                           spent=inactive, inside=shared.potassium_in, outside=shared.potassium_out)
export = shared.coat.Budding(cargo=er, capacity=shared.coat.free, loaded=loaded,
                             outbound=outbound, arrived=golgi).named("kcna3_export")
delivery = shared.coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("kcna3_delivery")
parts: tuple[Component, ...] = (route, export, delivery)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (single, pair, er, loaded, outbound, golgi, closed, opened, inactive)
}

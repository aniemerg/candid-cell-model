"""O95180 RHEA:29671. Conditional Cav3.2 surface pulse.
PMC2075129, recombinant human T-type channel currents, zinc inhibition
around 0.8 µM for Cav3.2. Use 0.08 U at the ZIP1 external 10 µM/U
scale. Approximate net inhibition at fixed depolarization with Hill
slope one. No assertion that zinc simply obstructs the pore.

Compare calcium pump recovery after equal Cav3.2 pulses with different
ZIP2 access to the same external zinc. Assume negligible zinc held by
channels. Each calcium enters from the existing finite bath. Count ready,
open and inactive forms together over the short interval without renewal.
"""

from cellmodel import Component, Quantity, Stock, U, flow, parameter, reads_amount
from runs.contributions.l08_cav31 import Cav31, calcium, bath
from runs.contributions.l09_zip4 import outside as zinc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cav32(Cav31):
    source = (
        "Borrow Cav3.1 fast transient kinetics and maximal calcium "
        "permeability. Apply zinc sensitivity to effective throughput "
        "without resolving changes to individual gating transitions."
    )
    external_zinc: Stock = reads_amount(U)
    half = parameter(0.08 * U, within=(0.001, 1000))
    entry = flow(
        source=Cav31.outside, target=Cav31.inside,
        rate=Cav31.permeability * Cav31.opened * Cav31.outside * half / (half + external_zinc),
        publish_total=True,
    )


ready, opened, inactive = (
    cell.stock(cytosol, "surface_cav32_" + state, U) for state in ("ready", "open", "inactive")
)
route = Cav32(ready=ready, opened=opened, inactive=inactive, outside=bath, inside=calcium,
              external_zinc=zinc)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U, inactive: 0 * U}

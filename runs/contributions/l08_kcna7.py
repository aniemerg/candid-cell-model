"""Q96RP8 RHEA:29463. Tentative human surface Kv1.7 homotetramers.
Gutman et al., Pharmacol Rev 2005 p482 summarize activation around
6 ms at +30 mV. PMC2151556 reports 66 ms inactivation at +40 mV
for the shorter mouse form in cell-attached recordings. Use those
separate assays only to bracket a slow-inactivation scenario with
roughly tenfold time separation, not as matched human rates.

At equal ready tetramers compare early and late Na/K pump use with
rapidly inactivating ERG3 in separate outward pulses. Count four
chains in each state. No synthesis, loss or recovery over the pulse.
One external K gained per cytosolic K lost.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions.l08_kcnh7 import ErgThree, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kv17(ErgThree):
    source = (
        "Reuse the single activation and inactivation topology and "
        "outward permeability. Borrow Kv1.5 first transition scale, "
        "with tenfold slower closure at fixed depolarization."
    )
    activation = parameter(4 / T, nonnegative=True)
    ratio = parameter(0.1, nonnegative=True)
    activate = flow(source=ErgThree.ready, target=ErgThree.opened, rate=activation * ErgThree.ready)
    inactivate = flow(source=ErgThree.opened, target=ErgThree.inactive,
                      rate=ratio * activation * ErgThree.opened)


ready, opened, inactive = (
    cell.stock(cytosol, "surface_kcna7_" + state, U) for state in ("ready", "open", "inactive")
)
route = Kv17(ready=ready, opened=opened, inactive=inactive, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U, inactive: 0 * U}

"""Q9NS40 RHEA:29463. Optional neuronal Kv11.3 homotetramers.
PMC6573403 Fig 5 reports roughly twofold faster inactivation than
activation of recombinant erg3 at positive potentials. Transfer only
this ratio to human KCNH7. Select an outward interval before recovery,
separate from l07_kcnh2 repolarization. This does not describe the
entire inwardly rectifying current-voltage relation.

Compare pump use at matched total Kv11.3 with different initially
available fractions. Count four chains per ready, open or inactive
channel over one pulse without renewal. Each K enters the pump bath
from cytosol, with membrane voltage externally maintained.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ErgThree(Component):
    source = (
        "Represent apparent rates by sequential transitions with "
        "activation over 1 T, twice as fast inactivation and Kv11.1 "
        "open permeability. Ignore residual steady conduction."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activation = parameter(1 / T, nonnegative=True)
    ratio = parameter(2, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    activate = flow(source=ready, target=opened, rate=activation * ready)
    inactivate = flow(source=opened, target=inactive, rate=ratio * activation * opened)
    outward = flow(source=inside, target=outside, rate=permeability * opened * inside, publish_total=True)


ready, opened, inactive = (
    cell.stock(cytosol, "surface_kcnh7_" + state, U) for state in ("ready", "open", "inactive")
)
route = ErgThree(ready=ready, opened=opened, inactive=inactive, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U, inactive: 0 * U}

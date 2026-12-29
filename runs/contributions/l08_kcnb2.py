"""Q92953 RHEA:29463. Conditional surface Kv2.2 homotetramers.
Use the control activation midpoint +19.5 mV (PMC8821747 Fig 1,
expressed channels) as a reference clamp, transferring the half
conductance criterion only. Omit PKC shifts, slow inactivation,
silent partners and voltage feedback. No native human voltage inferred.

Compare Na/K pump recovery for equal available and equilibrated
cohorts. Count four chains in any state, including retired tetramers.
Every K released is added to the pump-facing bath.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions.l08_kcna5 import Kv15, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Kv22(Kv15):
    source = (
        "Adopt the two-step delay, outward permeability and allocation "
        "bounds of Kv1.5. With 1/T reverse rates, assume 1/T then 2/T "
        "forward rates for closed:primed:open = 1:1:2 at equilibrium "
        "among survivors. Absolute relaxation time in T is unknown."
    )
    first = parameter(1 / T, nonnegative=True)
    arm = flow(source=Kv15.closed, target=Kv15.primed, rate=first * Kv15.closed)


closed, primed, opened = (
    cell.stock(cytosol, "surface_kcnb2_" + state, U) for state in ("closed", "primed", "open")
)
route = Kv22(closed=closed, primed=primed, conducting=opened, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(closed, 0 * U / T, source="Optional pulse of mature channels."),
    *(degradation(state, 0.05 / T, source="Borrow Kv1.5 mean residence of 20 T.")
      for state in (closed, primed, opened)),
)
start: dict[Stock, Quantity] = {closed: 0 * U, primed: 0 * U, opened: 0 * U}

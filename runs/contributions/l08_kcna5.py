"""P22460 RHEA:29463. Optional Kv1.5 homotetramer pulse.
PMID 10564152 reports two charge components for human Kv1.5 in
HEK293 cells with distinct voltage dependence. Approximate as two
sequential steps under sustained depolarization. The charge-voltage
midpoints are not microscopic rate constants.

Compare Na/K pump recovery with Kv1.4 at equal initially closed
surface channels. Count four polypeptides in every channel state.
Each outward event transfers one K from cytosol to the finite bath.
No auxiliary subunits, voltage evolution, or slow inactivation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Kv15(Component):
    source = (
        "Assume first sensor transition as fast as Kv1.4 lumped "
        "activation, half that rate for the later step, and 1/T "
        "reverse hazards at fixed outward bias. Match open Kv1.4 "
        "permeability. Model time is illustrative."
    )
    closed: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    # Allow the largest 4/T gating hazard plus retirement before rationing.
    ceiling = parameter(5 / T, nonnegative=True)
    closed_access = share(closed, capacity=ceiling * closed, grant=proportional)
    primed_access = share(primed, capacity=ceiling * primed, grant=proportional)
    open_access = share(conducting, capacity=ceiling * conducting, grant=proportional)
    first = parameter(4 / T, nonnegative=True)
    second = parameter(2 / T, nonnegative=True)
    reverse = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    arm = flow(source=closed, target=primed, rate=first * closed)
    reset = flow(source=primed, target=closed, rate=reverse * primed)
    activate = flow(source=primed, target=conducting, rate=second * primed)
    shut = flow(source=conducting, target=primed, rate=reverse * conducting)
    efflux = flow(source=inside, target=outside, rate=permeability * conducting * inside,
                  publish_total=True)


closed, primed, opened = (
    cell.stock(cytosol, "surface_kcna5_" + state, U) for state in ("closed", "primed", "open")
)
route = Kv15(closed=closed, primed=primed, conducting=opened, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(closed, 0 * U / T, source="Optional surface tetramer pulse."),
    *(degradation(state, 0.05 / T, source="Borrow KCC1 20 T residence irrespective of gating.")
      for state in (closed, primed, opened)),
)
start: dict[Stock, Quantity] = {closed: 0 * U, primed: 0 * U, opened: 0 * U}

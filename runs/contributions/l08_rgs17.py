"""The GTP substrate is already bound to Gi2 at the plasma membrane."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l08_gnai2 as gi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RgsAcceleration(Component):
    source = (
        "Q9UGC6 row 862462 (IBA, GAP), PMID 15096504 human RGS17 binding "
        "to active G alpha i1-3 and Gi pathway regulation. Model assistance "
        "of GNAI2 hydrolysis, not separate free GTP hydrolysis by RGS17. "
        "Assume access to rearranged Gi2 on the inner membrane face. "
        "PMC3130846 found modest activity on Go. As a sensitivity scale "
        "assume 1 U RGS17 adds one intrinsic hazard, not a measured Gi2 rate."
    )
    gap: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    acceleration = parameter(0.5 / (U * T), nonnegative=True)
    # Treat spontaneous and assisted hazards as additive competing exits.
    # Each event retains GDP in the same complex. Phosphate is buffered.
    assisted = acceleration * gap * active
    exits = share(active, capacity=gi.signal.intrinsic * active + assisted, grant=proportional)
    reset = flow(source=active, target=resting, rate=assisted, publish_total=True)


gap = cell.stock(cytosol, "membrane_active_rgs17", U)
control = RgsAcceleration(gap=gap, active=gi.active, resting=gi.resting)
supply = synthesis(gap, 0.1 * U / T, source="Assume membrane arrival balanced at 1 U.")
loss = degradation(gap, 0.1 / T, source="Borrow 10 T active lifetime from the Gi2 receptor pulse.")
parts: tuple[Component, ...] = (control, supply, loss)
# In the Gi2 pulse, activation extent minus both reset totals gives the
# change in active Gi2. Returning to resting permits another GTP exchange.
start: dict[Stock, Quantity] = {gap: 1 * U}

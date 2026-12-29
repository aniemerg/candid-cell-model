"""Resolve myosin availability for the existing MYO6 cargo return.

One active RAB11B occupies a MYO5A docking equivalent. Other users of
the recycling template are unchanged. Commander still limits sorting.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter,
    proportional, reads_amount, reads_flow, share, spend,
)
from runs.contributions.l11_recycling import recycling
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotorCapture(Component):
    source = (
        "Q15907 rows 444202 (IPI, Q9Y4I1, PMID 24006491) and 444208 "
        "(IMP, recycling). Use myosin Va and preloaded Rab for this pulse. "
        "Assume one docking equivalent per motor, 1 T residence and half "
        "occupancy at 1 U free partner. Protect engaged motors from loss."
    )
    rab: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(motor, capacity=ceiling * motor, grant=proportional)
    engage = cycle(
        rate=binding * rab * motor,
        per_cycle=[spend(1, rab), spend(1, motor), form(1, engaged)],
    )
    release = cycle(
        rate=escape * engaged,
        per_cycle=[spend(1, engaged), form(1, rab), form(1, motor)],
    )


class MotorReturn(Component):
    source = (
        "Assume half the nominal recycling request persists without Va. "
        "Restore full request at 0.5 U engaged motor and 1 U filament. "
        "Read tracks without consumption. ATP costs and cargo identity implicit."
    )
    engaged: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    delivery: Flow = reads_flow(U / T)
    sensitivity = parameter(1 / (U * U), nonnegative=True)
    modulate = control(
        target=delivery, replace=delivery.baseline * (0.5 + sensitivity * engaged * tracks),
    )


rab = cell.stock(cytosol, "endosomal_rab11b_gtp", U)
free = cell.stock(cytosol, "free_myo5a", U)
bound = cell.stock(cytosol, "rab11b_myo5a", U)
capture = MotorCapture(rab=rab, motor=free, engaged=bound)
traffic = MotorReturn(engaged=bound, tracks=filament, delivery=recycling.restore)
supply = synthesis(free, 0.05 * U / T, source="Net motor assembly balanced at one free U.")
loss = degradation(free, 0.05 / T, source="Illustrative 20 T mean free motor lifetime.")
# Release here and GluA1 loading in l11_myo5a_glua1 both draw on the engaged pair.
parts: tuple[Component, ...] = (capture, traffic, supply, loss,
                                Access(pool=bound).named("rab11b_myo5a_access"))
start: dict[Stock, Quantity] = {rab: 1 * U, free: 1 * U, bound: 0 * U}

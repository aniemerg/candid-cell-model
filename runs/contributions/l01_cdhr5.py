"""PMIDs 24725409 and 32209652. In brush-border cells compare
link formation and mobile actin contacts over a CDHR5 titration at
fixed CALML4 and CDHR2. Each link holds one cargo of each kind and
two MYO7B:CALML4 units. Only carriers in transit reserve filament.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_calml4 import ready, tip, filament, atp_c, adp_c, phosphate_c
from runs.contributions.l12_cav12 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TipAdhesion(Component):
    source = (
        "Assume CDHR5 cargo uses the same assembled motor as CDHR2, "
        "1 T unit capture and transit with one ATP budget. Pool adjacent "
        "microvilli. Assume rapid calcium occupancy with 1 U external "
        "midpoint, negligible depletion, 1 T unit-input encounter at "
        "saturation and 4 T contact residence."
    )
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    load = cycle(rate=capture * motor * cargo * track,
                 per_cycle=[move(1, motor, moving), spend(1, cargo), spend(1, track)])
    deliver = cycle(rate=travel * moving * atp,
                    per_cycle=[move(1, moving, second), move(1, atp, adp), form(1, pi), form(1, track)])
    bridge = cycle(rate=binding * first * second * calcium / (1 * U + calcium),
                   per_cycle=[move(1, first, linked), spend(1, second)], publish_extent=True)
    detach = cycle(rate=off * linked, per_cycle=[move(1, linked, first), form(1, second)])


cargo, moving, second, linked = (
    cell.stock(cytosol, name, U) for name in (
        "basal_cdhr5_cargo", "actb_myo7b_calml4_cdhr5", "tip_myo7b_calml4_cdhr5", "cdhr2_cdhr5_bridge",
    )
)
parts: tuple[Component, ...] = (
    TipAdhesion(motor=ready, cargo=cargo, track=filament, moving=moving, atp=atp_c, adp=adp_c,
                pi=phosphate_c, first=tip, second=second, calcium=bath, linked=linked),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, moving, second, linked)}

"""R-HSA-5610733. PMC8886809, mammalian Hh-responsive KIF7 tip
traffic depends on IFT and can occur without KIF7 microtubule
binding. Separate this increment from subsequent l12_kif7 end
occupancy. Compare tip extension and remaining tubulin at matched
basal KIF7 with different SMO input. Sum reserve, tip and capped.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import motor, slots, atp_c, adp_c
from runs.contributions.l12_gpr161 import smo, occupied
from runs.contributions.l12_kif7 import motor as delivered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kif7Passenger(Component):
    source = (
        "Borrow CPLANE launch capacity, catalytic kinesin-2 and one "
        "effective ATP per delivery at unit hazard. Use GPR161 1 U SMO "
        "half-response. Treat KIF7 as stable passenger with negligible "
        "return during initial accumulation."
    )
    reserve: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * U * T), nonnegative=True)
    _signal = free + bound
    enter = cycle(rate=transfer * reserve * motor * slots * atp * _signal / (1 * U + _signal),
                  per_cycle=[move(1, reserve, tip), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)


reserve = cell.stock(cytosol, "basal_kif7", U)
parts: tuple[Component, ...] = (
    Kif7Passenger(reserve=reserve, tip=delivered, motor=motor, slots=slots,
                  atp=atp_c, adp=adp_c, pi=phosphate_c, free=smo, bound=occupied),
)
start: dict[Stock, Quantity] = {reserve: 0 * U}

"""Q6IQ23, Q9BVG8. Resolve junctional KIFC3 retention on a finite
PLEKHA7:CAMSAP3 anchor. PMID 19041755 supports minus-end recruitment,
PMC4244195 supports USP47 delivery. Use the explicit terminal site
alongside l12_kifc3's background route on bulk polymer. A motor is
unavailable for background service while retained. No direct binding
between KIFC3 and PLEKHA7 asserted.

At fixed KIFC3 vary PLEKHA7 and compare local USP47 and CDH1 rescue.
Held contains one motor and the complete l01_camsap3.anchored unit
including junctional p120, PLEKHA7, CAMSAP3, minus end and terminal
dimer. Count mobile plus local USP47, one ATP per successful delivery.
No hepatocyte time mapping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_camsap3 import anchored
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kifc3 import motor, mobile, local, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotorDock(TransContact):
    source = "Borrow PLEKHA7 anchor encounter 1/(U T) and 2 T residence."


class TerminalDelivery(Component):
    source = (
        "Assume an anchored route at the l12_kifc3 saturated track "
        "scale 1/(U² T). One delivery ends occupancy. The original "
        "USP47 departure and editing reactions apply to the product."
    )
    retained: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    deliver = cycle(rate=transit * retained * cargo * atp,
                    per_cycle=[move(1, retained, anchor), form(1, motor), move(1, cargo, arrived),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


held = cell.stock(cytosol, "junction_p120_plekha7_camsap3_kifc3", U)
parts: tuple[Component, ...] = (
    MotorDock(receptor=motor, sites=anchored, occupied=held),
    TerminalDelivery(retained=held, anchor=anchored, motor=motor, cargo=mobile,
                     arrived=local, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=motor).named("kifc3_access"),
    Access(pool=anchored).named("plekha7_end_access"),
    Access(pool=held).named("plekha7_motor_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

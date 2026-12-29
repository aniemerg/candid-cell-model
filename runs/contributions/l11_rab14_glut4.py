"""A Rab14 endosomal GLUT4 cohort reaches the common exocyst.

With equal DENND6A and GDP-Rab14 compare surface glucose transport,
storage recycling and ADAM10 recovery. Count engaged once with active
Rab14 and internal GLUT4. Release one Pi per completed handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_trarg1 import internal, held
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_exocyst import free
from runs.contributions.l11_rab14 import inactive, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabFourteenDelivery(Component):
    source = (
        "R-HSA-2255343 PMID 22908308 adipocyte imaging distinguishes "
        "Rab14 endosomal delivery from Rab10 storage vesicles. Reuse "
        "DENND6A exchange conditional on access to this compartment. "
        "Assume the shared STX16 capacity limits endosomal sorting, "
        "without inferring direct STX16 binding. Borrow Rab10 unit "
        "capture, 2/T Rab access and one hydrolysis upon exocyst handoff. "
        "Buffer water. Liver totals do not set adipocyte availability."
    )
    rab: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(rab, capacity=limit * rab, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * rab * cargo, per_cycle=[move(1, cargo, engaged), spend(1, rab)])
    deliver = cycle(rate=transit * engaged * site,
                    per_cycle=[move(1, engaged, tethered), spend(1, site), form(1, resting), form(1, pi)],
                    publish_extent=True)


engaged = cell.stock(cytosol, "endosomal_glut4_rab14_gtp", U)
parts: tuple[Component, ...] = (
    RabFourteenDelivery(rab=active, resting=inactive, cargo=internal, engaged=engaged,
                        site=free, tethered=held, pi=phosphate_c),
    # The exocyst handoff above and the AS160 brake of l11_as160_irap both
    # draw on the engaged vesicle. One policy, owned here with the stock.
    Access(pool=engaged).named("endosomal_glut4_rab14_gtp_access"),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}

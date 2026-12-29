"""First-pass cytosolic UbcH8 charging with ubiquitin.

O14933. PMC2527107 Table 1, in vitro E1-Ub specificity constants
50.7 versus 65500 M^-1 s^-1 for UbcH8 versus UbcH7. Borrow only
the ratio for dilute E2 at fixed compartment volume. Compare UBE2L3
charging at matched UBA1 and ubiquitin pulses. Stop at the UBE2L6
thioester, counting it once in E2 and Ub totals. No downstream
acceptor inferred. Only free E2 turns over during this interval.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UbcH8Loading(Component):
    source = (
        "Scale the 2/(U T) UbcH7 coefficient of l09_ube2l3 by the "
        "measured specificity ratio. UBA1 activation already pays ATP."
    )
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter((2 * 50.7 / 65500) / (U * T), nonnegative=True)
    charge = cycle(rate=transfer * donor * acceptor,
                   per_cycle=[move(1, donor, released), move(1, acceptor, product)],
                   publish_extent=True)


free = cell.stock(cytosol, "free_ube2l6", U)
charged = cell.stock(cytosol, "ube2l6_ub", U)
charging = UbcH8Loading(donor=loaded, released=enzyme, acceptor=free, product=charged)
parts: tuple[Component, ...] = (
    charging, Access(pool=free).named("ube2l6_access"),
    synthesis(free, 0 * U / T, source="Pulse only as for UBE2L3."),
    degradation(free, 0.1 / T, source="Borrow 10 T idle UBE2L3 lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, charged: 0 * U}

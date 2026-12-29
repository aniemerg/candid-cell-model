"""Reversible loss of initiation competence in the shared cytosolic pool."""

from cellmodel import (
    Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share,
)
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Readiness(Component):
    source = (
        "R03 CPX-5223 Description (ECO:0005547, inferred) assigns decoding "
        "to the small subunit. CPX-2716 Description (ECO:0000353) describes "
        "delivery of initiator tRNA to 40S by eIF2. Treat free as competent "
        "capacity and waiting as the same ribosome equivalents lacking that "
        "machinery. Large subunits and basal factor supply remain implicit. "
        "Reversibility, first-order rates and sharing are illustrative. "
        "Withdrawal competes with starts under the existing free ceiling. "
        "Leave withdrawal off in the original all-competent scenario."
    )
    ready: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    withdrawal = parameter(0 / T, nonnegative=True)
    recovery = parameter(0.4 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(waiting, capacity=ceiling * waiting, grant=proportional)
    lose = flow(source=ready, target=waiting, rate=withdrawal * ready, publish_total=True)
    regain = flow(source=waiting, target=ready, rate=recovery * waiting, publish_total=True)


waiting = cell.stock(cytosol, "waiting_40s_capacity", U)
readiness = Readiness(ready=tr.free, waiting=waiting)
parts: tuple[Component, ...] = (readiness,)
# The whole synthetic unit already starts in translation.free.
start: dict[Stock, Quantity] = {waiting: 0 * U}

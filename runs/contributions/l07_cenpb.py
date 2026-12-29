"""Finite CENP-B binding can accelerate entry of renewed sites into mitosis.

P07199 IC 134674 and IDA 134680 motivate centromeric DNA occupancy.
PMC4421092 reports about half the centromeric CENP-C after CENP-B loss
in human cell comparisons. Borrow only this relative abundance contrast.
Assume CENP-C availability limits presentation to the existing MIS12
cohort. A twofold rate ratio is a hypothesis, not measured timing.

Supply 1 U of renewed positions and set renewal.mitotic to one. Compare
0.2 versus 2 U free CENP-B binding units. The 1 U DNA binding capacity
is independent of the kinetochore position ledger. Neither occupancy nor
the signal creates sites. Only presentation timing changes. Treat dimers
as preformed units and the short binding cohort as closed.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, function,
    parameter, reads_amount, reads_flow, spend,
)
from runs.contributions.l07_mis18 import renewal
from runs.nuclear_inventory import cell, nucleus


@function(units_of="baseline")
def occupied_share(baseline: Quantity, occupied: Quantity, vacant: Quantity) -> Quantity:
    total = occupied + vacant
    return baseline * (occupied / total) if total.value else 0 * baseline


class CenpbBinding(Component):
    source = "PMC4421092. Assume unit-input association in 1 T and 2 T mean residence."
    free: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    transfer: Flow = reads_flow(U / T)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    gain = parameter(1, nonnegative=True)
    bind = cycle(
        rate=association * free * vacant,
        per_cycle=[spend(1, free), spend(1, vacant), form(1, occupied)],
    )
    detach = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, free), form(1, vacant)],
    )
    present = control(
        target=transfer,
        replace=transfer.baseline + gain * occupied_share.of(transfer.baseline, occupied, vacant),
    )


cenpb = cell.stock(nucleus, "free_cenpb_units", U)
vacant = cell.stock(nucleus, "unoccupied_cenpb_boxes", U)
occupied = cell.stock(nucleus, "occupied_cenpb_boxes", U)
start: dict[Stock, Quantity] = {cenpb: 1 * U, vacant: 1 * U, occupied: 0 * U}
binding = CenpbBinding(free=cenpb, vacant=vacant, occupied=occupied, transfer=renewal.present)
parts: tuple[Component, ...] = (binding,)

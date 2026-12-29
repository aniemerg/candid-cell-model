"""R-HSA-9839113 includes COX5A (P20674). Choose a vulnerable
matrix-facing orphan pool before commitment to complex IV. Use
the existing AFG3L2 release and ATP-dependent destruction routes.
Exclude exposure after protection by assembly partners.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_afg3l2_capture import client
from runs.contributions.l03_cox15 import partners
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AccessoryReservation(Component):
    source = (
        "One COX5A per human oxidase partner set as in l03_timm23_sort. "
        "Bookkeeping reservation before heme allocation, without imposing "
        "a structural docking order. Assume 1 T at unit complement."
    )
    orphan: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    reserve = cycle(rate=binding * orphan * complement,
                    per_cycle=[move(1, complement, complete), spend(1, orphan)], publish_extent=True)


free = cell.stock(matrix, "unpaired_cox5a", U)
rest = cell.stock(matrix, "oxidase_accessories_without_cox5a_or_heme_a", U)
capture, pools = client("cox5a", free)
parts: tuple[Component, ...] = (
    *capture, AccessoryReservation(orphan=free, complement=rest, complete=partners),
)
# Replace an equal pulse of pre-counted partners by free and rest.
# Free + bound + retired + cumulative reservations counts all COX5A.
# Only release restores the client, both exits restore one hexamer.
start: dict[Stock, Quantity] = {free: 0 * U, rest: 0 * U, **pools}

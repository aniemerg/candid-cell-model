"""R-HSA-9838004. ATP5PO (P48047) is a candidate LONP1 client.
Select only free imported OSCP. PMC8020751 supports one OSCP per
monomeric ATP synthase. Reserve the other partners of the F1/stalk
complement together without implying an order of structural assembly.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_atp5f1b import complement
from runs.contributions.l03_lonp1 import LonCapture, lon, atp_m, adp_m, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class StalkReservation(Component):
    source = "Assume 1 T recruitment at unit partner abundance like ATPAF1 capture."
    oscp: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=binding * oscp * partners,
                 per_cycle=[move(1, partners, full), spend(1, oscp)], publish_extent=True)


free, held, retired, rest = (
    cell.stock(matrix, name, U) for name in (
        "free_atp5po", "lonp1_bound_atp5po", "retired_atp5po", "head_stalk_complement_without_oscp",
    )
)
# Borrow P5CS reversible capture, assuming similar exposure. Only
# returned OSCP can be recruited again. Count one per reserved set.
# l03_atp5f1c forms the partner set from a central stalk and b, d, F6.
parts: tuple[Component, ...] = (
    LonCapture(protease=lon, client=free, held=held, retired=retired,
               atp=atp_m, adp=adp_m, pi=phosphate).named("lon_atp5po"),
    StalkReservation(oscp=free, partners=rest, full=complement),
    Access(pool=free).named("oscp_access"),
    Access(pool=held).named("lon_oscp_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, retired, rest)}

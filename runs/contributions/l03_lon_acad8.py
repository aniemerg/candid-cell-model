"""R-HSA-9838093. Select ACAD8 as a matrix LONP1 client.
Binding removes accessible enzyme from isobutyryl-CoA oxidation
until dissociation or ATP-dependent degradation. Assume release
recovers a competent site and ignore FAD salvage from digestion.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acad8 import active, loss
from runs.contributions.l03_lonp1 import lon_model, lon, atp_m, adp_m, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


# Replace the prior effective loss, preserving its high ATP hazard
# in the dilute limit at unit free protease. PMID 29449567 Data 2
# row 43 and the local 10 min/T mapping are retained in l03_acad8.
Capture = lon_model(2 * loss / U)
held = cell.stock(matrix, "lonp1_bound_acad8", U)
retired = cell.stock(matrix, "retired_acad8", U)
route = Capture(protease=lon, client=active, held=held, retired=retired,
                atp=atp_m, adp=adp_m, pi=phosphate).named("lonp1_acad8_capture")
# At equal BCKDH input vary P5CS occupancy. Count ACAD8 in free,
# held and retired states and compare ETF and HIBCH delivery.
parts: tuple[Component, ...] = (route, Access(pool=held).named("lon_acad8_access"))
start: dict[Stock, Quantity] = {held: 0 * U, retired: 0 * U}

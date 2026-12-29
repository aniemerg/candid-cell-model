"""Q9Y6N9. Can one intestinal harmonin pool supply both sides of a link?

PMIDs 24725409, 26812018 and 32209652 motivate a CDHR5 cohort
requiring USH1C for targeting. Assume the same ANKS4B-bearing
adaptor as for CDHR2, one per exposed tail before MYO7B capture.
Use a matched intestinal pulse without preloaded CDHR5 or CDHR2.
No inference that all CDHR5 cargo needs this preassembled pair.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cdhr5 import cargo
from runs.contributions.l12_cdhr2 import Budding, SurfaceDelivery, CargoCommitment, free, pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecondBrushCargo(CargoCommitment):
    source = "Match CDHR2 unit capture and stable commitment to isolate adaptor competition."


er, loaded, transit, golgi, exposed = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_cdhr5", "copii_cdhr5", "outbound_cdhr5", "golgi_cdhr5", "basal_unpaired_cdhr5",
))
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("cdhr5_export"),
    SurfaceDelivery(arrived=golgi, exposed=exposed).named("cdhr5_surface"),
    SecondBrushCargo(exposed=exposed, pair=pair, ready=cargo),
)
# Vary CDHR5 at fixed CDHR2, USH1C and coat. Compare CDHR2 motor
# occupancy and tip bridges. Each basal cargo, moving or delivered
# unit retains one pair. Each bridge retains two. Only loaded holds coat.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

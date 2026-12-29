"""Q9Y6N9. Can one intestinal harmonin pool supply both sides of a link?

PMIDs 24725409, 26812018 and 32209652 motivate a CDHR5 cohort
requiring USH1C for targeting. Assume the same ANKS4B-bearing
adaptor as for CDHR2, one per exposed tail before MYO7B capture.
Use a matched intestinal pulse without preloaded CDHR5 or CDHR2.
No inference that all CDHR5 cargo needs this preassembled pair.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cdhr5 import cargo
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cdhr2 import Budding, SurfaceDelivery, CargoCommitment, cdhr2_loss, free, pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SecondBrushCargo(CargoCommitment):
    source = "Match CDHR2 unit capture and stable commitment to isolate adaptor competition."


er, loaded, transit, golgi, exposed = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_cdhr5", "copii_cdhr5", "outbound_cdhr5", "golgi_cdhr5", "basal_unpaired_cdhr5",
))
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("cdhr5_export"),
    SurfaceDelivery(arrived=golgi, exposed=exposed).named("cdhr5_surface"),
    SecondBrushCargo(exposed=exposed, pair=pair, ready=cargo),
    # Commitment and retirement both draw on the unpaired surface pool,
    # so the owner publishes the split once here.
    Access(pool=exposed).named("basal_unpaired_cdhr5_access"),
    # CDHR5 has no half-life or copy number in either hepatocyte table,
    # so the unpaired cohort borrows the measured CDHR2 coefficient that
    # l12_cdhr2 owns (PMID 29449567 Data 2 row 6829, 16.154 and 15.397 h
    # at 10 min per T), taken from there rather than restated so a
    # correction reaches both partners. Unknown, not zero.
    degradation(exposed, cdhr2_loss,
                source="Borrow the measured CDHR2 half-life for the unpaired CDHR5 cohort, "
                       "a partner in the same complex with no estimate of its own."),
)
# Vary CDHR5 at fixed CDHR2, USH1C and coat. Compare CDHR2 motor
# occupancy and tip bridges. Each basal cargo, moving or delivered
# unit retains one pair. Each bridge retains two. Only loaded holds coat.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

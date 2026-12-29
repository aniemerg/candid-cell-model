"""ANK3-dependent beta-IV spectrin placement at intercalated discs.

PMID 24445605 describes cardiac beta-IV spectrin targeting context.
PMID 25239140 in mouse cardiomyocytes supports ankyrin-dependent
spectrin and CaMKII-delta localization. Transfer to a cardiac-only
ANK3 pulse, excluding epithelial and axonal inputs. Hold channels
fixed to isolate the scaffold effect from channel targeting.

Replace prelocalized site input with mobile SPTBN4. Compare free
CaMKII-delta and PLN marking with varying ANK3. Count deposited
ankyrin even after spectrin loss. Site, kinase-bound and processed
spectrin hold no additional ankyrin beyond this deposited count.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_sptbn4 import site
from runs.contributions.l06_ank3 import ank3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DiscPlacement(Component):
    source = (
        "Assume one stable ANK3 anchor per effective SPTBN4 site. "
        "Borrow ankyrin capture 1/(U T) from l06_ank3. Assume no "
        "repeat placement after local spectrin turnover in this pulse."
    )
    mobile: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    place = cycle(rate=capture * mobile * anchor,
                  per_cycle=[move(1, mobile, available), move(1, anchor, deposited)],
                  publish_extent=True)


mobile = cell.stock(cytosol, "mobile_cardiac_sptbn4", U)
deposited = cell.stock(cytosol, "disc_ank3_anchors", U)
parts: tuple[Component, ...] = (
    DiscPlacement(mobile=mobile, anchor=ank3, available=site, deposited=deposited),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, deposited: 0 * U}

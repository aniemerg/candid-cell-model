"""Q8NI35 PMIDs 11927608 and 12021270. Select ZO-3 carboxyl
tail recognition by PATJ PDZ6, and PALS1 docking through L27.
Assume ZO-3 PDZ1 remains claudin-bound and the apical CRB1-PALS1
pair can join at an adjacent junction. Require reverse-order release
as a limiting case. Compare ZO-1 access across CRB1 delivery pulses.
Count one claudin and one ZO-3 in both assemblies, and one CRB1
and PALS1 only in the bridge. No bulk barrier inference.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_crb1 import bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tjp3 import junction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PatjBridge(MatrixContact):
    source = (
        "Match CRB1 and ZO-3 1/(U T) association and 0.5/T "
        "dissociation for both steps. Stable PATJ pulse."
    )


free, recruited, bridge = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_patj", "claudin_tjp3_patj", "claudin_tjp3_patj_pals1_crb1",
))
parts: tuple[Component, ...] = (
    PatjBridge(receptor=free, matrix=junction, bound=recruited).named("patj_pdz6"),
    PatjBridge(receptor=recruited, matrix=bound, bound=bridge).named("patj_l27"),
    Access(pool=junction).named("tjp3_junction_access"),
    Access(pool=recruited).named("patj_junction_access"),
    Access(pool=bound).named("crb1_pals1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

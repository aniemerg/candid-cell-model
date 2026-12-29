"""At fixed CRB1 delivery vary accessible apical CRB3 and follow
PALS1 competition, PATJ redistribution and ZO-3 availability. Count
one of each partner per complete junctional bridge.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_patj import PatjBridge, free, junction
from runs.contributions.l05_crb1 import pals1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CrbThreeContact(PatjBridge):
    source = (
        "R-HSA-420661 PMIDs 11964389 and 16129888. Select CRB3A tail "
        "binding PALS1 then PATJ via L27. Assume PATJ PDZ6 remains "
        "accessible for claudin-associated ZO-3 as in l02_patj. Use "
        "ordered assembly with reverse release and borrow 1/(U T) "
        "capture and 0.5/T escape for each step. Stable surface cohort."
    )


tail, pair, ternary, bridge = (cell.stock(cytosol, name, U) for name in (
    "apical_crb3a", "crb3a_pals1", "crb3a_pals1_patj", "crb3a_pals1_patj_tjp3_claudin",
))
parts: tuple[Component, ...] = (
    Access(pool=pals1).named("available_pals1_access"),
    Access(pool=free).named("available_patj_access"),
    Access(pool=pair).named("crb3a_pals1_access"),
    Access(pool=ternary).named("crb3a_pals1_patj_access"),
    CrbThreeContact(receptor=tail, matrix=pals1, bound=pair).named("crb3a_capture"),
    CrbThreeContact(receptor=pair, matrix=free, bound=ternary).named("crb3a_patj"),
    CrbThreeContact(receptor=ternary, matrix=junction, bound=bridge).named("crb3a_bridge"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tail, pair, ternary, bridge)}

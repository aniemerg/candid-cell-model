"""R-HSA-1564143. Lose mobile type X before recruitment to fibrils.

PMID 2542740 reports human synovial collagenase attack on native
chick type X and a resistant fragment around 32 kDa at 35 C.
Transfer susceptibility to the mobile human cohort. Human P08253
supports an alternative MMP2 route. Do not assign identical cut
positions. Keep each set of products as one trimer equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col10a1 import mobile
from runs.contributions.l02_mmp1 import active as mmp1
from runs.contributions.l02_mmp2_iv import BasementCollagenTurnover
from runs.contributions.l02_mmp15 import active as mmp2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MobileTypeXTurnover(BasementCollagenTurnover):
    source = (
        "Assume both compete with mat return and II fibril binding "
        "at the same 1 T capture scale as the matrix patch at unit "
        "input. Reuse native IV dissociation and processing rates. "
        "Resolve the first loss of an intact trimer, without further "
        "fragment turnover. Buffer water and catalytic metals."
    )


held1, held2, pieces1, pieces2 = states = tuple(
    cell.stock(cytosol, "collagen_x_" + label, U)
    for label in ("held_mmp1", "held_mmp2", "mmp1_fragment_set", "mmp2_fragment_set")
)
parts: tuple[Component, ...] = (
    MobileTypeXTurnover(enzyme=mmp1, substrate=mobile, held=held1,
                        product=pieces1).named("mmp1_type_x"),
    MobileTypeXTurnover(enzyme=mmp2, substrate=mobile, held=held2,
                        product=pieces2).named("mmp2_type_x"),
)
# At fixed type X secretion and II/XI patches vary gelatinase supply
# and compare X association and return to mats. Add each held and
# fragmented set once to type X totals and each held enzyme once.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

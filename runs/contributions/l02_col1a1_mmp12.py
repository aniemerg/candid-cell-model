"""P02452. Distinguish reversible MMP12 binding from collagen loss.

PMID 19932771 human skin type I collagen with MMP12 catalytic
domain supports both binding and multisite cleavage. Apply only
to exposed processed trimers before crosslinking. Count all pieces
together as a type I fragment set for subsequent unfolding and
gelatin processing. No inference of specific cleavage order.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_mmp2_iv import BasementCollagenTurnover
from runs.contributions.l02_mmp12 import active
from runs.contributions.l02_mmp14 import fragments
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeOneMMP12(BasementCollagenTurnover):
    source = (
        "Match l01_col3a1 1/(U T) capture and 0.2/T commitment. "
        "Allow escape at 0.5/T as in the reversible type IV model. "
        "Assume processed MMP12 retains catalytic-domain access. "
        "No relative human rates inferred. Buffer water and metals."
    )


held = cell.stock(cytosol, "matrix_mmp12_collagen_i", U)
parts: tuple[Component, ...] = (
    TypeOneMMP12(enzyme=active, substrate=collagen, held=held, product=fragments, turnover=0.2 / T),
)
# Compare type III processing and gelatin generation at matched
# MMP12 with turnover on or off. Held retains two COL1A1 chains,
# one COL1A2 and one MMP12 until either release or cleavage.
start: dict[Stock, Quantity] = {held: 0 * U}

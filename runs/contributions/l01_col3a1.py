"""PMID 19932771, MMP12 catalytic domain and human skin collagen.
Use only the accessible N- and C-processed type III trimer cohort.
Compare elastin engagement and MMP1 use at matched MMP12 supply.
Each occupied or fragmented set holds three COL3A1 chain equivalents.
Only the occupied set retains the enzyme.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_mmp12 import active
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MmpTwelveTypeThree(CollagenaseThree):
    source = (
        "Assume processed enzyme can access the same triple helix as "
        "the isolated domain. Borrow basal MMP13 1/(U T) capture and "
        "5 T productive residence. Pool multisite products in one set "
        "without assigning fragment lengths. Water buffered."
    )


held = cell.stock(cytosol, "matrix_mmp12_collagen_iii", U)
fragments = cell.stock(cytosol, "matrix_mmp12_collagen_iii_fragment_sets", U)
parts: tuple[Component, ...] = (
    MmpTwelveTypeThree(free=active, substrate=third, held=held, product=fragments),
)
start: dict[Stock, Quantity] = {held: 0 * U, fragments: 0 * U}

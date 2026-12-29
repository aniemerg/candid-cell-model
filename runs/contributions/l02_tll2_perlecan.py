"""Q9Y6L7. TLL2 as a third tolloid protease for perlecan LG3 release.

Reactome R-HSA-3814820 lists BMP1, TLL1, TLL2 and cathepsin L1 for
this cut. PMID 15591058 (recombinant endorepellin and cultured mouse
and human cells) shows BMP-1/Tolloid-family proteases release LG3 at
the physiological site; its abstract names the family, not members,
and gives no efficiencies. PMID 11313359 (purified recombinant mouse
enzymes) measured pro-lysyl oxidase as the first mTLL-2 substrate,
processed 15-fold less efficiently than by BMP-1. l02_tolloid already
uses that for pro-LOX.

Coded here: free TLL2 binds intact matrix perlecan domain V, cuts
once and returns. While bound it is absent from pro-LOX processing
in l02_tolloid and protected from free loss, and each cut moves one
intact perlecan of l02_hspg2 to the trimmed pool and adds one LG3
of l09_perlecan. The capture, 1/15 of BMP1, is borrowed from the
pro-LOX ratio and its transfer to perlecan is assumed. Compare
active LOX, LG3 and intact perlecan at matched pro-LOX and perlecan
as the TLL2 cohort varies. Nothing happens without the optional
extracellular TLL2 cohort. Cathepsin L1 stays unassigned.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l02_tll1_perlecan import TolloidLg3Release
from runs.contributions.l02_tolloid import tll2
from runs.contributions.l09_perlecan import lg3, remainder
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Tll2Lg3Release(TolloidLg3Release):
    source = (
        "R-HSA-3814820, PMID 15591058. Capture (1/15)/(U T) borrowed "
        "from the mTLL-2 to BMP-1 pro-LOX ratio (PMID 11313359), "
        "turnover 1/T as for BMP1 on perlecan. One cut, buffered "
        "water. The enzyme is retained and returns with the products."
    )


held = cell.stock(cytosol, "extracellular_tll2_perlecan", U)
parts: tuple[Component, ...] = (
    Tll2Lg3Release(enzyme=tll2, intact=perlecan, held=held, remainder=remainder,
                   domain=lg3, capture=(1 / 15) / (U * T)).named("l02_tll2_perlecan_lg3"),
)
# Held counts one TLL2 and one intact perlecan until the cut.
start: dict[Stock, Quantity] = {held: 0 * U}

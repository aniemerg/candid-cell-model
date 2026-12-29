"""P45452. Two competing extracellular MMP13 substrates.

PMID 9065415 reports cleavage of large tenascin C and collagen XIV
by human collagenase-3. Select accessible large-isoform TNC patches
in l02_tenascin and free type XIV trimers before fibril retention.
Assume occupied contacts protect during the pulse. Score loss of
the intact presentation state without assigning a cleavage pattern
or claiming that every fragment loses integrin-binding ability.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col14a1 import secreted
from runs.contributions.l02_mmp13 import CollagenaseThree, active
from runs.contributions.l02_tenascin import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixPresentationLoss(CollagenaseThree):
    source = (
        "Borrow MMP13 type II capture 1/(U T) and occupied lifetime "
        "5 T. Equal access is a comparison assumption independent of "
        "collagenase domain requirements. Water and metals buffered."
    )


held_tnc, cut_tnc, held_xiv, cut_xiv = states = tuple(
    cell.stock(cytosol, "matrix_mmp13_" + name, U)
    for name in ("tnc_patch", "tnc_patch_fragments", "xiv_trimer", "xiv_fragment_set")
)
parts: tuple[Component, ...] = (
    MatrixPresentationLoss(free=active, substrate=site, held=held_tnc, product=cut_tnc).named("mmp13_tnc"),
    MatrixPresentationLoss(free=active, substrate=secreted, held=held_xiv, product=cut_xiv).named("mmp13_xiv"),
)
# Vary XIV input at fixed TNC and compare talin engagement and VI
# retention. Both held pools retain one MMP13 each. Count one patch
# per TNC state and three COL14A1 chains per XIV state.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

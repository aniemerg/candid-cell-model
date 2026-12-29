"""Q92743 PMID 16377621 recombinant human HTRA1 cleavage of
fibronectin. PMID 21297635 supports substrate-induced activation.
Only intact mobile FN can enter. Compare aggrecan processing
and TGM2 incorporation at fixed trimer input. Count one trimer
and one FN equivalent in the occupied state and one complete set
of fragments per FN. No direct MMP3 activation assigned.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l09_htra1 import active
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibronectinHtraCapture(CollagenaseThree):
    source = (
        "Borrow HTRA1-aggrecan one bulky client per trimer, "
        "1/(U T) productive encounter and 0.2/T processing. "
        "Fold catalytic activation into occupancy. Water buffered."
    )


held = cell.stock(cytosol, "matrix_htra1_held_fn1", U)
fragments = cell.stock(cytosol, "matrix_htra1_fn1_fragment_set", U)
parts: tuple[Component, ...] = (
    FibronectinHtraCapture(free=active, substrate=free, held=held, product=fragments),
)
start: dict[Stock, Quantity] = {held: 0 * U, fragments: 0 * U}

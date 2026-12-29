"""Q9BQ65 GO:0034477, UniProt USB1_HUMAN and PMID 22899009.
Human U6 trimming produces a 2',3'-cyclic phosphate end. Represent
a cohort requiring this maturation before particle entry. Exclude U6atac
and already packaged molecules. RNA units count molecules, so excised
terminal residues leave the accounting boundary.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs.contributions.l04_thumpd2 import processing
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class U6EndProcessing(Component):
    source = (
        "Pool trimming with rapid subsequent packaging. Assume equal "
        "susceptibility of m2G72-marked and unmarked precursors. Each "
        "baseline already includes its substrate. Use a linear enzyme "
        "factor normalized to 1 U, preserving the 1 T reference delay. "
        "Slower trimming allows additional time for THUMPD2 action."
    )
    enzyme: Stock = reads_amount(U)
    plain: Flow = reads_flow(U / T)
    modified: Flow = reads_flow(U / T)
    trim_plain = control(target=plain, replace=plain.baseline * enzyme / (1 * U))
    trim_modified = control(target=modified, replace=modified.baseline * enzyme / (1 * U))


usb1 = cell.stock(nucleus, "active_usb1", U)
trimming = U6EndProcessing(enzyme=usb1, plain=processing.plain_entry, modified=processing.marked_entry)
supply = synthesis(usb1, 0.1 * U / T, source="Match THUMPD2 model nuclear supply.")
loss = degradation(usb1, 0.1 / T, source="Borrow THUMPD2 model 10 T active lifetime.")
parts: tuple[Component, ...] = (trimming, supply, loss)
start: dict[Stock, Quantity] = {usb1: 1 * U}

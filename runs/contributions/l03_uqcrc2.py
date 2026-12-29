"""P22695, R-HSA-9866132. Matrix-facing core 2 is retained
with core 1 in complex III. An electronic peptidase annotation
alone does not identify a physiological cleavage substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l03_uqcrc1 import second
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


message = cell.stock(cytosol, "uqcrc2_mrna", U)
engaged = cell.stock(cytosol, "uqcrc2_ribosomes", U)
precursor = cell.stock(cytosol, "precursor_uqcrc2", U)
# Assume the same presequence import as UQCRC1. PMID 29449567
# row 5252 nondividing hepatocytes, 214.456 and 205.073 h.
# Borrow total half-life for unpaired mature protein at 10 min/T.
loss = 0.693147 / (209.7645 * 6 * T)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("uqcrc2", precursor, second)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_uqcrc2"),
    Access(pool=second).named("matrix_uqcrc2_access"),
    degradation(second, loss, source="Total protein proxy for free core 2 as for core 1."),
)
# At fixed core 1 compare pairing after a message pulse. Each
# leader marks a free, paired or retired core 2 equivalent.
start.update({message: 0 * U, engaged: 0 * U, precursor: 0 * U})

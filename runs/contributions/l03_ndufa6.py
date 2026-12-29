"""P56556. PMC8762328 identifies NDUFA6 as one of two LYR
partners of NDUFAB1. In the explicit DMAC1 cohort require
one A6 per complementary set before l10_acp commits two ACP.
Keep NDUFB9 in the remainder. This accounting order does not
assign a physical contact between A6 and the distal arm or
NADH dehydrogenase activity to A6.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l03_dmac1 import before_a6
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l03_uqcc6 import FinalSubunit
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_complex_i import partners
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ReserveA6(FinalSubunit):
    source = "Borrow complex III reservation slope 0.5/(U T). Assume rapid folding after MPP."


message, engaged, precursor = (
    cell.stock(cytosol, "ndufa6_" + label, U) for label in ("mrna", "ribosomes", "precursor")
)
free = cell.stock(matrix, "free_ndufa6", U)
# PMID 29449567 row 2945. Mean nondividing hepatocyte half-life
# of 77.161 and 76.606 h for unassembled A6 at local 10 min/T.
loss = 0.693147 / (76.8835 * 6 * T)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("ndufa6", precursor, free)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_ndufa6"),
    ReserveA6(precursor=before_a6, subunit=free, product=partners),
    Access(pool=free).named("ndufa6_access"),
    degradation(free, loss, source="Total protein proxy, orphan loss may be faster."),
)
# Compare NDUFAB1 availability and quinone reduction across A6
# inputs at matched DMAC1 flux. Each reservation retains one A6.
start.update({s: 0 * U for s in (message, engaged, precursor, free)})

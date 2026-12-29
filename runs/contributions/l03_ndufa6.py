"""P56556. PMC8762328 identifies NDUFA6 as one of two LYR
partners of NDUFAB1. In the explicit DMAC1 cohort require
one A6 per complementary set before l10_acp commits two ACP.
Q9Y6M9 supplies the second LYR site. This accounting order does not
assign a physical contact between A6 and the distal arm or
NADH dehydrogenase activity to A6.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_dmac1 import before_a6
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_complex_i import partners
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ReserveLyr(Component):
    source = (
        "Require one of each LYR partner before both ACP can "
        "commit. At 1 U B9 preserve prior A6 reservation slope. "
        "No direct A6:B9 interaction implied."
    )
    precursor: Stock = reads_amount(U)
    a6: Stock = reads_amount(U)
    b9: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    joining = parameter(0.5 / (U * U * T), nonnegative=True)
    reserve = cycle(rate=joining * precursor * a6 * b9,
                    per_cycle=[move(1, precursor, product), spend(1, a6), spend(1, b9)],
                    publish_extent=True)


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
message9, engaged9, precursor9 = (
    cell.stock(cytosol, "ndufb9_" + label, U) for label in ("mrna", "ribosomes", "precursor")
)
free9 = cell.stock(matrix, "free_ndufb9", U)
# Same hepatocyte dataset row 2963, 389.153 and 251.492 h.
# Wide replicate spread. Treat the midpoint as provisional.
loss9 = 0.693147 / (320.3225 * 6 * T)
delivery9, initial9 = matrix_delivery("ndufb9", precursor9, free9)
parts += (
    tr.Translation(message=message9, free=tr.free, engaged=engaged9, product=precursor9).named("translate_ndufb9"),
    *delivery9,
    Access(pool=free9).named("ndufb9_access"),
    degradation(free9, loss9, source="Total B9 half-life proxy as for A6."),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_ndufa6"),
    ReserveLyr(precursor=before_a6, a6=free, b9=free9, product=partners),
    Access(pool=free).named("ndufa6_access"),
    degradation(free, loss, source="Total protein proxy, orphan loss may be faster."),
)
# Compare NDUFAB1 availability and quinone reduction across A6
# inputs at matched DMAC1 flux. Each reservation retains one A6.
start.update({s: 0 * U for s in (message, engaged, precursor, free)})
start.update(initial9)
start.update({s: 0 * U for s in (message9, engaged9, precursor9, free9)})

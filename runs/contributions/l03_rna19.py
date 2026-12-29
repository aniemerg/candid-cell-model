"""R-HSA-6785722, PMID 21559454. Human RNA19 composition
PMC10855489. Select a heavy-strand cohort with outer ends
resolved and both internal junctions intact. Process 5' first
for this cohort. One released 16S can enter FASTKD2 while the
remaining Leu(UUR)-ND1 still awaits matrix ELAC2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_fastkd2 import pre16
from runs.contributions.l03_nd1_tail import bare
from runs.contributions.l03_prorp import LeaderRelease, active, prorp, sdr5c1, rna19, primary, precursor
from runs.contributions.l03_trnt1 import cut
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrailerRelease(Component):
    source = (
        "Borrow nuclear ELAC2 1/(U T) for the matrix isoform. "
        "Assume dilute RNA, permissive cofactors and buffered water."
    )
    enzyme: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=cleavage * enzyme * joined,
                  per_cycle=[move(1, joined, trna), form(1, message)], publish_extent=True)


joined = cell.stock(matrix, "mt_leu_uur_nd1", U)
elac2 = cell.stock(matrix, "active_elac2", U)
# Mathieson PMID 29449567 Data 2 row 1436. Use whole hepatocyte
# mean half-life for matrix enzyme with assumed 10 min/T.
loss = 0.693147 / (24.105 * 6 * T)
parts: tuple[Component, ...] = (
    LeaderRelease(reader=active, partner=sdr5c1, nuclease=prorp, precursor=rna19,
                  competitor1=primary, competitor2=precursor, leader=pre16, trimmed=joined).named("rna19_first_cut"),
    TrailerRelease(enzyme=elac2, joined=joined, trna=cut, message=bare),
    synthesis(elac2, loss * (1 * U), source="Balance assumed unit matrix abundance."),
    degradation(elac2, loss, source="Whole-cell ELAC2 half-life proxy."),
)
# Each second cut delivers equal amounts to TRNT1 and ND1 tailing.
# First minus second cumulative releases gives remaining joined RNA.
start: dict[Stock, Quantity] = {joined: 0 * U, elac2: 1 * U}

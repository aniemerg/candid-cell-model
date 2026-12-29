"""R-HSA-6785722, PMID 21559454. Human RNA19 composition
PMC10855489. Select a heavy-strand cohort with outer ends
resolved and both internal junctions intact. Process 5' first
for this cohort. One released 16S can enter FASTKD2 while the
remaining Leu(UUR)-ND1 still awaits matrix ELAC2.

CPX-2240 mitochondrial RNase Z (Complex Portal human table line
2120, ECO:0005547): one ELAC2 Q9BQ52 on two TRMT10C Q7L0Y3 and four
HSD17B10 Q99714 with two zinc and one tRNA. PMID 21593607 places
ELAC2 at mitochondrial tRNA 3' ends in human cells. Human cryo-EM
PMID 38824131 and PMID 39516281 keep the pre-tRNA on the same
TRMT10C-SDR5C1 platform for 5' cleavage, 3' cleavage and CCA
addition, with the platform positioning ELAC2. ELAC2 held there is
a separate stock. It is taken from the reader pool that PRORP and
the purine 9 writer use, and so from free HSD17B10 tetramers.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_fastkd2 import pre16
from runs.contributions.l03_nd1_tail import bare
from runs.contributions.l03_prorp import LeaderRelease, paired, prorp, rna19, primary, precursor
from runs.contributions.l03_trnt1 import cut
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrailerRelease(Component):
    source = (
        "Borrow nuclear ELAC2 1/(U T) for the free matrix isoform. "
        "Assume dilute RNA, permissive cofactors and buffered water. "
        "ELAC2 held on the TRMT10C-SDR5C1 platform cuts the same "
        "junction. Assume a fourfold higher coefficient there. The size "
        "of the gain and which mt-tRNAs depend on it are not resolved "
        "from CPX-2240, so set assisted per cohort when a ratio is measured."
    )
    enzyme: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    assisted = parameter(4 / (U * T), nonnegative=True)
    split = cycle(rate=(cleavage * enzyme + assisted * platform) * joined,
                  per_cycle=[move(1, joined, trna), form(1, message)], publish_extent=True)


class RnaseZAssembly(Component):
    source = (
        "CPX-2240. One ELAC2 per assembled TRMT10C pair and SDR5C1 "
        "tetramer. Assume 1 U affinity, matching the PRORP recruitment "
        "scale in l03_prorp, with 1/T release. A platform holding ELAC2 "
        "leaves the reader pool, and held ELAC2 escapes free loss. "
        "Buffer zinc. Assume PRORP and ELAC2 exclude each other at the "
        "acceptor end."
    )
    reader: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=bind * reader * nuclease,
                     per_cycle=[spend(1, reader), spend(1, nuclease), form(1, held)],
                     publish_extent=True)
    separate = cycle(rate=release * held,
                     per_cycle=[spend(1, held), form(1, reader), form(1, nuclease)])


joined = cell.stock(matrix, "mt_leu_uur_nd1", U)
elac2 = cell.stock(matrix, "active_elac2", U)
held = cell.stock(matrix, "trmt10c_sdr5c1_elac2", U)
# Mathieson PMID 29449567 Data 2 row 1436. Use whole hepatocyte
# mean half-life for matrix enzyme with assumed 10 min/T.
# Niu PMID 35579278 EV2 Tab3 row 8500 gives 3.94e4 ELAC2 copies per
# primary hepatocyte, all compartments. HSD17B10 and TRMT10C have no
# estimate there, which is unknown and not zero. Keep synthetic U, so
# which partner limits the complex is a scenario input, not a result.
loss = 0.693147 / (24.105 * 6 * T)
parts: tuple[Component, ...] = (
    LeaderRelease(reader=paired, nuclease=prorp, precursor=rna19,
                  competitor1=primary, competitor2=precursor, leader=pre16, trimmed=joined).named("rna19_first_cut"),
    TrailerRelease(enzyme=elac2, platform=held, joined=joined, trna=cut, message=bare),
    RnaseZAssembly(reader=paired, nuclease=elac2, held=held).named("l03_rnase_z_assembly"),
    Access(pool=elac2).named("free_matrix_elac2_access"),
    synthesis(elac2, loss * (1 * U), source="Balance assumed unit matrix abundance."),
    degradation(elac2, loss, source="Whole-cell ELAC2 half-life proxy."),
)
# Each second cut delivers equal amounts to TRNT1 and ND1 tailing.
# First minus second cumulative releases gives remaining joined RNA.
# Free plus held ELAC2 is the matrix total. Vary TRMT10C or ELAC2 and
# compare leader release with trailer release at fixed RNA19 input.
start: dict[Stock, Quantity] = {joined: 0 * U, elac2: 1 * U, held: 0 * U}

"""UP-Q9Y2R5. MRPS17 joins the small subunit scaffold before MRPS10 and MRPS33.

UniProt Q9Y2R5 (2026_04, read): MRPS17 is a structural constituent of
the ribosome (GO:0003735, HDA, PMID 11402041) and part of the
mitochondrial small ribosomal subunit (GO:0005763, IDA, PMID 25838379,
the human mitoribosome structure as the entry cites it).

l03_mrps10 builds the small subunit from a scaffold particle plus
imported MRPS10 and MRPS33, and l03_mrps34 makes the assembled subunit
decay at a rate set by free MRPS34. MRPS17 had no amount of its own, so
it could not limit anything. Here free MRPS17 joins the scaffold first,
and the particle that already holds it is what MRPS10 and MRPS33
complete.

Another component sees the subunit supply depend on a third protein.
With MRPS17 short, scaffolds wait, fewer small subunits form, and
matrix translation, the initiation route of l03_mtif3, the monosome
joining of l03_mpv17l2 and every mtDNA-encoded subunit downstream see
it. Because l03_mrps34 lets the assembled subunit decay, a lasting
shortage is not recovered by stored particles.

The order relative to MRPS10 and MRPS33 is bookkeeping, as that module
says of its own pair; the structure gives positions, not a sequence.
Import of MRPS17 is absorbed in an effective supply, since no
Translation makes it here, and the resting amount is one unit as for
the other subunit cohorts, so the default cell keeps its scaffold and
only waits one mean step longer for the first subunits. Particles are
conserved: one scaffold with MRPS17 per scaffold consumed.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_mrps10 import scaffold, with_s17
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SubunitAddition(Component):
    source = (
        "UniProt Q9Y2R5 for membership; no rate is given anywhere here. "
        "Assumed one MRPS17 per particle and 1/(U T) addition, the "
        "scale l03_mrps10 uses for its own pair, so this step is not "
        "slower than the rest of the assembly. No dissociation once "
        "added, as for the other structural subunits of this cohort."
    )
    subunit: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    add = cycle(rate=binding * subunit * scaffold,
                per_cycle=[spend(1, subunit), move(1, scaffold, product)], publish_extent=True)


free = cell.stock(matrix, "free_mrps17", U)
parts: tuple[Component, ...] = (
    SubunitAddition(subunit=free, scaffold=scaffold, product=with_s17).named("l03b_mrps17_addition"),
    Access(pool=free).named("l03b_free_mrps17_access"),
    synthesis(free, 0.05 * U / T, source="Effective import balancing loss at one unit of free subunit. No Translation makes it here."),
    degradation(free, 0.05 / T, source="Borrow the 20 T free lifetime of the other unassembled matrix subunits."),
)
# The scaffold and the particle with MRPS17 keep their declarations and
# starts with their owner in l03_mrps10. Illustrative: lower free MRPS17
# and compare small subunits, vacant monosomes and matrix peptide output.
start: dict[Stock, Quantity] = {free: 1 * U}

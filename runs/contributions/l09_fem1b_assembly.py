"""CRL2-FEM1B assembles from a FEM1B:CUL2:RBX1 set and a shared elongin pair.

Complex Portal CPX-2218 (ECO:0000353): RBX1 P62877, CUL2 Q13617,
ELOC Q15369, ELOB Q15370 and FEM1B Q9UK73, copy numbers unresolved.
PMID 15601820 (cultured human cells): a VHL-box receptor joins
CUL2:RBX1 only through the Elongin B:C pair. PMID 29779948 (human
cell reporter screens): CRL2 receptors of the FEM1 family remove
proteins with C-terminal degrons. PMID 34562363 (cultured cells and
structures): FEM1B captures reduced FNIP1. No assembly rate is
reported.

The active CRL2-FEM1B of l06_slbp_fem1b was a supplied stock, so no
subunit could limit it. Give it an assembly route in the convention
of l09_fem1c and l09_appbp2. One FEM1B with a neddylated CUL2:RBX1
core, counted as a set, takes one mobile ELOB:ELOC pair of l04_elob
and becomes one active ligase. Only the idle ligase gives the pair
back. Ligase holding SLBP or FNIP1 keeps it.

What limits: the elongin pair. It is one finite pool shared with
FEM1A, FEM1C, KLHDC10, APPBP2, LRR1, nuclear KLHDC2, the CRL5
adaptors and elongin A, and it is empty until an idle ligase
releases it. A FEM1B set pulse therefore assembles only as fast as
other ligases give pairs up, and takes pairs from them in turn. The
supported shared substrates already hang on the assembled pool:
SLBP in l06_slbp_fem1b and reduced FNIP1 in l09_fem1b. Follow their
tagged and peptide stocks, and FLCN GAP supply, as the products.
Neddylation of the core is taken as done, as in l09_fem1c. Silent
without a FEM1B set pulse or directly supplied active ligase.

Compare tagged SLBP and FNIP1 at equal FEM1B sets across the elongin
pair released by FEM1A, and FEM1A client tagging across FEM1B sets.
Count one FEM1B, CUL2 and RBX1 in the set and in every ligase
state, one elongin pair in every ligase state. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l06_slbp_fem1b import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fem1bAssembly(ElonginExchange):
    source = (
        "CPX-2218, PMID 15601820. Assumed, the l04_elob values used "
        "for every receptor: 1/(U T) pairing and 2 T mean release of "
        "the idle ligase. No FEM1B-specific affinity for the pair."
    )


precursor = cell.stock(cytosol, "fem1b_nedd8_cul2_rbx1_sets", U)
# Borrowed. Non-dividing primary human hepatocytes, CUL2 half-lives 78.996
# and 65.99 h (PMID 29449567, Data 2, row 1084), mean 72.49 h, applied to
# the whole set at the conventional 10 min per T. FEM1B itself not measured.
set_loss = 0.693147 / (72.49 * 6 * T)
parts: tuple[Component, ...] = (
    Fem1bAssembly(pair=pair, partner=precursor, complexed=active).named("l09_assemble_fem1b"),
    Access(pool=precursor).named("l09_fem1b_precursor_access"),
    synthesis(precursor, 0 * U / T, source="Optional FEM1B set input. No Translation makes FEM1B yet."),
    degradation(precursor, set_loss, source="Borrowed CUL2 hepatocyte half-life, PMID 29449567."),
)
# The idle active ligase keeps the 0.1/T loss and the policy of
# l06_slbp_fem1b. That loss retires its elongin pair with it, as
# l04_elob states for FEM1A.
start: dict[Stock, Quantity] = {precursor: 0 * U}

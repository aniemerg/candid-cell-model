"""GP-Q9H4K7-1902775. MTG2 holds mtEF-Tu, so assembly competes with elongation.

PMID 34135318 (Cipullo, Rorbach and colleagues 2021, abstract read;
cryo-EM of mitoribosomes from human cells with GTPBP5 depleted or
overexpressed): besides placing GTPBP5 in the last steps of mt-LSU
biogenesis, the structures "reveal an unexpected involvement of the
elongation factor mtEF-Tu in mt-LSU assembly, where mtEF-Tu interacts
with GTPBP5, similar to its interaction with tRNA during translational
elongation".

l03_mtg2 already lets MTG2 assist MRM2 methylation of the 16S rRNA, and
l03_terminal_arg keeps the GTP-loaded mtEF-Tu that carries charged tRNA
to the ribosome. The two never met. Here free MTG2 and GTP-loaded
mtEF-Tu bind each other reversibly.

Another component sees one pool serve two jobs. An MTG2 pulse takes
GTP-loaded mtEF-Tu away from ternary complex formation, so terminal
arginine delivery and matrix translation slow, while mtEF-Tu that is
held is not available to bind exposed 39S particles, so 16S methylation
slows too. TSFM reloading of spent mtEF-Tu is untouched, and the
nucleotide on either factor is not hydrolyzed by this binding.

Limits. The abstract reports an interaction, not its affinity, its
stoichiometry or whether the bound factor acts on the particle, so this
is sequestration only: no change to the methylation rate itself. MTG2
is an optional pulse that starts at zero in l03_mtg2, so the default
cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mtg2 import factor
from runs.contributions.l03_terminal_arg import ready
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class FactorSequestration(Component):
    source = (
        "PMID 34135318, interaction only. Assumed: one mtEF-Tu per MTG2, "
        "1/(U T) association and a 2 T stay, the scale l03_mtg2 borrows "
        "from MTERF4 for its own particle binding. No affinity was "
        "reported and none is fitted."
    )
    assembly: Stock = reads_amount(U)
    elongation: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=binding * assembly * elongation,
                 per_cycle=[move(1, assembly, held), spend(1, elongation)], publish_extent=True)
    part = cycle(rate=parting * held,
                 per_cycle=[move(1, held, assembly), form(1, elongation)], publish_extent=True)


held = cell.stock(matrix, "mtg2_tufm_gtp", U)
parts: tuple[Component, ...] = (
    FactorSequestration(assembly=factor, elongation=ready, held=held).named("l03_mtg2_tufm_sequestration"),
    Access(pool=held).named("l03_mtg2_tufm_access"),
)
# Free MTG2 keeps its policy in l03_mtg2 and GTP-loaded mtEF-Tu in
# l03_terminal_arg. Illustrative: pulse MTG2 and compare 16S methylation
# with arginyl delivery to the ribosome.
start: dict[Stock, Quantity] = {held: 0 * U}

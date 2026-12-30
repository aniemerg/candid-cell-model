"""UP-Q53H82. LACTB2 cuts the MT-CO1 message and lowers COX1 output.

UniProt Q53H82 (2026_04, read): LACTB2 is a matrix endoribonuclease
(GO:0004521, IDA, PMID 26826708; the entry notes the cleavage product
keeps a free 3'-OH). That study (Levy 2016, human cells; abstract read)
finds that knocking LACTB2 down accumulates many mitochondrial
transcripts while overexpressing it has the opposite effect, and
concludes that the enzyme takes part in mitochondrial RNA turnover.

This cell degrades matrix RNA through the phosphorolytic degradosome of
l03_matrix_decay, with FASTKD4 protecting the MT-ND3 message in
l03_fastkd4, and keeps polyadenylated MT-CO1 for m1A marking in
l03_trmt61b, translation, and the arrested-ribosome route of
l03_co1_arrest. No endonuclease touched it.

Here LACTB2 cleaves the polyadenylated MT-CO1 message into fragments.
Another component sees COX1 synthesis fall with it: fewer templates mean
less new COX1 for the MITRAC route of l02_cox14 and l02_coa3, fewer
m1A1472 marks and so less SAH from that site, and fewer ribosomes
arrested on the message in l03_co1_arrest. The enzyme is retained and
its fragments are not recycled here.

Only the MT-CO1 message is resolved. The study reports many transcripts;
the others keep the routes their owners gave them, so the effect here
understates the reported one. The cleavage site, the free 3'-OH end and
any specificity are not modeled, and the fragments have no further fate.
MT-CO1 message starts empty in l03_trmt61b, so the default cell is
unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_trmt61b import co1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MessageCleavage(Component):
    source = (
        "PMID 26826708 for the activity, the compartment and the "
        "direction of the effect on transcript amount; it reports no "
        "rate in these units. Assumed 0.1/(U T) at unit enzyme and "
        "message, the exposure-dependent loss scale that l03_fastkd4 "
        "uses for an unprotected matrix message, so this endonuclease "
        "and the degradosome are comparable at unit pools. Water "
        "buffered and the enzyme retained. One fragment equivalent per "
        "message, counted as one unit."
    )
    enzyme: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * message,
                   per_cycle=[move(1, message, fragments)], publish_extent=True)


active = cell.stock(matrix, "active_lactb2", U)
fragments = cell.stock(matrix, "mt_co1_message_fragments", U)
# Measured: non-dividing primary human hepatocyte LACTB2 half-lives
# 133.167 and 140.893 h (Mathieson et al., PMID 29449567, row 2366,
# gene-level). Mean on the 10 min per T clock this family uses, applied
# to the active enzyme as a proxy for the whole protein.
loss = 0.693147 / (137.03 * 6 * T)
parts: tuple[Component, ...] = (
    MessageCleavage(enzyme=active, message=co1, fragments=fragments).named("l03b_lactb2_co1_cleavage"),
    Access(pool=active).named("l03b_active_lactb2_access"),
    synthesis(active, loss * (1 * U), source="Balance one unit of active matrix enzyme at the measured loss."),
    degradation(active, loss, source="Measured hepatocyte LACTB2 half-life, PMID 29449567 row 2366."),
)
# The MT-CO1 message keeps its policy with its owner in l03_trmt61b.
# Illustrative: supply the message and compare new COX1, paired MITRAC
# and m1A1472 marking with LACTB2 at zero, one and two units.
start: dict[Stock, Quantity] = {active: 1 * U, fragments: 0 * U}


# LACTB2 (UniProt Q53H82, GO:0004521) supplies the matrix pool read by MessageCleavage.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "LACTB2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

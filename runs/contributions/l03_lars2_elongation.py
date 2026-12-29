"""GP-Q15031-0004823. Leucyl-tRNA reaches the ribosome and the tRNA returns.

PMID 10684970 (Bullard 2000, abstract read) cloned human mitochondrial
leucyl-tRNA synthetase, showed that the mature protein works as a
monomer and aminoacylates tRNA(Leu), and determined Km and kcat for
ATP:PPi exchange and for aminoacylation. l03_lars2 carries that
charging on both the unmarked and the m1A58-marked tRNA Leu(UUR) of
l03_trmt61b.

The step after it was missing. Charged leucyl-tRNA had no consumer, so
every charging event removed one tRNA from the pool for good: TRMT61B
had less substrate to mark, matrix leucine only left the compartment
through charging and BCAT2, and the leucine never reached a peptide.

Here TUFM:GTP of l03_terminal_arg takes each charged form into a
ternary complex and delivers it to a translating small subunit,
extending the same peptide tracer that l03_tyr_extension lengthens.
Delivery returns the deacylated tRNA to the pool it came from, bare or
marked, and leaves TUFM:GDP for TSFM exchange.

Another component sees three things. The tRNA Leu(UUR) pool recirculates
instead of draining, so the m1A58 marking of l03_trmt61b keeps running.
Leucine delivered to peptide is leucine no longer available to activate
GLUD1 and GLUD2 (l03_glud1_leucine, l03_glud2_leucine) or to charge
again, so translation itself ends that signal. And these two limbs draw
on the same TUFM:GTP as the terminal Arg and Tyr steps and the mt-LSU
assembly step of l03_mtg2.

Leucine starts at zero in l03_lars2, so the default cell is unchanged.
Each extension spends one GTP equivalent, already held on TUFM, and
releases one phosphate. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_lars2 import first, second
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_terminal_arg import ready, spent
from runs.contributions.l03_trmt61b import marked, trna
from runs.contributions.l03_tyr_extension import TyrExtension, product as acceptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class LeuExtension(TyrExtension):
    source = (
        "PMID 10684970 established the charged product; it reports no "
        "delivery or elongation rate. Borrow the 1/(U T) ternary "
        "capture and 0.1/(U U T) dilute extension of l03_tyr_extension, "
        "so leucine and tyrosine delivery differ only in their pools. "
        "Both charged forms are taken as equally competent for "
        "delivery, since the reported m1A58 effect is on the T loop "
        "and its consequence for elongation is unresolved. The "
        "deacylated tRNA returns to the form it was charged in."
    )


product = cell.stock(matrix, "leucine_extended_peptide", U)
bare_ternary = cell.stock(matrix, "tufm_gtp_leu_trna_before_m1a58", U)
marked_ternary = cell.stock(matrix, "tufm_gtp_leu_trna_m1a58", U)
parts: tuple[Component, ...] = (
    LeuExtension(recycled=ready, loaded=first, ternary=bare_ternary, chain=acceptor,
                 particles=small, longer=product, carrier=trna, used=spent,
                 pi=phosphate).named("l03b_leu_extension_before_m1a58"),
    LeuExtension(recycled=ready, loaded=second, ternary=marked_ternary, chain=acceptor,
                 particles=small, longer=product, carrier=marked, used=spent,
                 pi=phosphate).named("l03b_leu_extension_m1a58"),
    Access(pool=bare_ternary).named("l03b_leu_ternary_before_m1a58_access"),
    Access(pool=marked_ternary).named("l03b_leu_ternary_m1a58_access"),
)
# TUFM:GTP, the charged forms, the peptide tracer and the small subunit
# keep their owners' policies. Illustrative: pulse matrix leucine and
# compare peptide output, free tRNA Leu(UUR) and GLUD2 activation.
start: dict[Stock, Quantity] = {
    product: 0 * U, bare_ternary: 0 * U, marked_ternary: 0 * U,
}

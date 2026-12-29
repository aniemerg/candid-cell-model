"""UPM-P52815. MRPL12 precursor: import to POLRMT, or CUL3 and the proteasome.

PMID 37526061 abstract (Ji et al. 2023, human renal tubular
epithelial cells): CUL3 binds MRPL12 and induces its K63-linked
ubiquitination, mainly at K150. CUL3 knockdown stabilised MRPL12, and
high glucose raised CUL3 and the ubiquitination. UniProt P52815 states
that this leads to proteasomal degradation. MRPL12 acts in the matrix
while CUL3 and the proteasome are cytosolic, so the chain exposed to
them is taken to be the precursor before import. That placement is an
inference. The substrate adaptor was not named, so the CUL3-RBX1 core
of l09_spop is read directly and is not debited.

PMID 26586915 abstract (Nouws et al. 2016): MRPL12 is cleaved during
import by MPP and then, inefficiently, by a second peptidase. Loss of
its ribosomal partner MRPL10 removes the long form only, and MRPL12
knockdown destabilises POLRMT and lowers mitochondrial transcription.
So a mature fraction persists off the ribosome. This module supplies
only that fraction. Ribosomal MRPL12 and the second cleavage are not
resolved: unknown, not zero.

l03_slc25a36 already lets nonribosomal MRPL12 hold and stimulate
POLRMT, but nothing made it. Here a cytosolic precursor crosses TOM,
TIM23 and the PAM motor and is cleaved by MPP through matrix_delivery
of l03_tfam_import. Free MRPL12 now has a loss, and POLRMT-bound
MRPL12 is protected, as bound POLRMT already was from its own loss.

Another component sees more CUL3 core give less free MRPL12, less
protected POLRMT and slower matrix RNA extension, while the LSP and
HSP1 promoters see the matching change in free POLRMT. Precursor made
equals import intermediates plus free, bound and retired MRPL12 plus
tagged, proteasome-bound and digested chains. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_turnover as p
from runs.contributions.l03_slc25a36 import mrpl12
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging, core_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mrpl12Tagging(Tagging):
    source = (
        "PMID 37526061, qualitative. No rate is taken from it. Assume "
        "0.1/(U^2 T), a tenth of the l09_spop coefficient because no "
        "adaptor was identified. At 0.5 U core and 1 U donor this is "
        "0.05/T against 1/T capture by a free entry site, so about 5% "
        "of precursor is lost at rest. One donor package per chain."
    )


precursor = cell.stock(cytosol, "mrpl12_precursor", U)
tagged = cell.stock(cytosol, "cul3_tagged_mrpl12_precursor", U)
occupied = cell.stock(cytosol, "proteasome_mrpl12_precursor", U)
products = cell.stock(cytosol, "mrpl12_precursor_peptides", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("mrpl12", precursor, mrpl12)
parts += (
    synthesis(
        precursor, 0.00525 * U / T,
        source=(
            "Effective translation of the nonribosomal fraction only. "
            "Assumed to hold 0.1 U of free matrix MRPL12, a tenth of "
            "the POLRMT stock, plus the 5% tagged before import. No "
            "MRPL12 row in the hepatocyte tables."
        ),
    ),
    degradation(mrpl12, 0.05 / T, source="Assume the 20 T POLRMT lifetime for free MRPL12. Bound form protected."),
    p.Access(pool=precursor).named("l03_mrpl12_precursor_access"),
    Mrpl12Tagging(ligase=core_c, donor=donor, client=precursor,
                  tagged=tagged).named("l03_cul3_mrpl12_tagging"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l03_deliver_mrpl12_precursor"),
    p.Process(bound=occupied, free=p.free, products=products).named("l03_process_mrpl12_precursor"),
)
# Illustrative: vary the CUL3 core as a proxy for the high-glucose rise
# and compare free POLRMT, rna_ends_plus_c and LSP initiation.
start.update({precursor: 0.005 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U})

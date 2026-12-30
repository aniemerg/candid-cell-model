"""Translation and nuclear delivery of human SNRPA1.

UniProt P09661, doi 10.1038/s41467-023-36489-x, PMID 10385517. Use one free nuclear
U2-A prime chain to support progression of a supplied immature U2 particle. SNRPB2,
RNA and further partners are separate requirements.

Free SNRPA1 can combine with SNRPB2 and a supplied Sm-loaded RNA. An entire 12S
particle is produced only after all three enter the same event. No free U2 is
created at translation.

UniProtKB P09661, 255 residues. Matching RefSeq Select NM_003090.4. Human Protein
Atlas hepatocytes, ENSG00000131876, 37.3 nCPM. Use one representative message per
million normalized counts in U. Whole-gene RNA is a scenario weight. It cannot
identify an isoform, establish an absolute protein concentration or demonstrate
coexistence with the complex.

Borrow 10 residues/s from Morisaki et al., PMID 27313040, translation reporters in
U2OS cells. Assume 600 s/T. Use 2 delivery stage(s) totaling 1 T in the absence of
loss. Precursors compete between delivery and loss, with illustrative survival
0.97561. Free nuclear loss competes with assembly. Ignore turnover while bound.
Transit, loss and protection are assumptions. Keep the pre-existing nuclear start
and introduce no new complex at delivery.
"""

from cellmodel import T, U
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.expression_sources import Delivery
from runs.nuclear_inventory import cell
from runs.contributions.l04_snrpb2 import a as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "snrpa1_rna_factors_precursor", U)
entry, decay, translation, start = translated_product(
    "snrpa1_rna_factors_", 37.3 * U / 1_000_000, True,
    (600 * 10 / 255) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "snrpa1_rna_factors_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=available).named("snrpa1_rna_factors_nuclear_access"),
    Access(pool=precursor).named("snrpa1_rna_factors_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("snrpa1_rna_factors_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("snrpa1_rna_factors_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

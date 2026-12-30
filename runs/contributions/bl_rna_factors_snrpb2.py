"""Translation and nuclear delivery of human SNRPB2.

UniProt P08579, doi 10.1038/s41467-023-36489-x, PMID 10385517. Consider free nuclear
U2-B double prime and a competing interaction that temporarily removes it from U2
assembly. RNA and SNRPA1 are independently needed.

The same free SNRPB2 can be captured by GABPB2 or enter an immature U2 particle.
partner_access owns the allocation. Completing U2 can eventually support processing
of other messages.

UniProtKB P08579, 225 residues. Matching RefSeq Select NM_003092.5. Human Protein
Atlas hepatocytes, ENSG00000125870, 160.3 nCPM. Use one representative message per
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
from runs.contributions.l04_snrpb2 import b as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "snrpb2_rna_factors_precursor", U)
entry, decay, translation, start = translated_product(
    "snrpb2_rna_factors_", 160.3 * U / 1_000_000, True,
    (600 * 10 / 225) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "snrpb2_rna_factors_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=precursor).named("snrpb2_rna_factors_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("snrpb2_rna_factors_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("snrpb2_rna_factors_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

"""Translation and nuclear delivery of human NXT1.

UniProt Q9UKK6, PMID 22893130, Complex Portal CPX-2433. The same free nuclear NXT1
can enter the NXF1 export pair or contribute to another NXF particle. Receptor
delivery and mRNA export are distinct steps.

Free NXT1 competes between NXF5 and NXF1 assembly. The latter pair can become
occupied by gene-specific export in runs.transcript_production. l04_nxf1 retains the
allocation.

UniProtKB Q9UKK6, 140 residues. Matching RefSeq Select NM_013248.3. Human Protein
Atlas hepatocytes, ENSG00000132661, 15.8 nCPM. Use one representative message per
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
from runs.contributions.l08_assembly import nxt1 as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "nxt1_rna_factors_precursor", U)
entry, decay, translation, start = translated_product(
    "nxt1_rna_factors_", 15.8 * U / 1_000_000, True,
    (600 * 10 / 140) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "nxt1_rna_factors_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=precursor).named("nxt1_rna_factors_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("nxt1_rna_factors_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("nxt1_rna_factors_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

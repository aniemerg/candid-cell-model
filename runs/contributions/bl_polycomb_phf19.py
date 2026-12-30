"""Translation and nuclear delivery of human PHF19.

Complex Portal CPX-2329, PMC3926938. Consider a nuclear-competent PHF19 partner. The
roster with EZH2 is inferred. Consider competition to enter different complexes
without assigning PHF19 methyltransferase activity.

The free Q5T6S3 partner can enter assemble_2329 or exchange into the PCL3 branch.
PclExchange.partner_access in l05_pcl3 already provides the allocation.

UniProtKB Q5T6S3, 580 residues. Matching RefSeq Select NM_015651.3. Human Protein
Atlas hepatocytes, ENSG00000119403, 1.5 nCPM. Use one representative message per
million normalized counts in U. Whole-gene RNA is a scenario weight. It cannot
identify an isoform, establish an absolute protein concentration or demonstrate
coexistence with the complex.

Borrow 13.8 residues/s from Pichon et al., PMID 27597760, Fig. 5D, tagged endogenous
POLR2A in HeLa cells. Assume 600 s/T. Use 2 delivery stage(s) totaling 1 T in the
absence of loss. Precursors compete between delivery and loss, with illustrative
survival 0.97561. Free nuclear loss competes with assembly. Ignore turnover while
bound. Transit, loss and protection are assumptions. Keep the pre-existing nuclear
start and introduce no new complex at delivery.
"""

from cellmodel import T, U
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.expression_sources import Delivery
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import specific2 as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "phf19_polycomb_precursor", U)
entry, decay, translation, start = translated_product(
    "phf19_polycomb_", 1.5 * U / 1_000_000, True,
    (600 * 13.8 / 580) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "phf19_polycomb_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=precursor).named("phf19_polycomb_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("phf19_polycomb_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("phf19_polycomb_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

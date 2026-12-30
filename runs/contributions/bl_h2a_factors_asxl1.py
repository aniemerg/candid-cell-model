"""Translation and nuclear delivery of human ASXL1.

Complex Portal CPX-414, PMID 20436459, PMC10411902. One unbound ASXL1 can associate
with a free BAP1 shared with competing partners. Count a preassembled BAP1-ASXL1
supply separately. Binding does not make an extra free BAP1.

Free ASXL1 may capture BAP1 before other ASXL proteins do. The intact PR-DUB supply
is a separate background input.

UniProtKB Q8IXJ9, 1541 residues. Matching RefSeq Select NM_015338.6. Human Protein
Atlas hepatocytes, ENSG00000171456, 148.4 nCPM. Use one representative message per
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
from runs.contributions.bl_h2a_erase_414 import asxl1 as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "asxl1_h2a_factors_precursor", U)
entry, decay, translation, start = translated_product(
    "asxl1_h2a_factors_", 148.4 * U / 1_000_000, True,
    (600 * 10 / 1541) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "asxl1_h2a_factors_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=available).named("asxl1_h2a_factors_nuclear_access"),
    Access(pool=precursor).named("asxl1_h2a_factors_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("asxl1_h2a_factors_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("asxl1_h2a_factors_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

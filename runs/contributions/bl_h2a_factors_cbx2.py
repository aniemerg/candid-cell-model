"""Translation and nuclear delivery of human CBX2.

Complex Portal CPX-7544 is an inferred roster. Consider free CBX2 for association
with RNF2, BMI1 and PHC3. Assume that release from an existing complex can replenish
the same free CBX2. Assume no catalytic transfer by free CBX2.

Free CBX2 joins released CBX2. A full RNF2-BMI1-CBX2-PHC3 unit is needed before the
new enzyme can act on H2A.

UniProtKB Q14781, 532 residues. Matching RefSeq Select NM_005189.3. Human Protein
Atlas hepatocytes, ENSG00000173894, 1 nCPM. Use one representative message per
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
from runs.contributions.bl_h2a_write_7544 import cbx2 as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "cbx2_h2a_factors_precursor", U)
entry, decay, translation, start = translated_product(
    "cbx2_h2a_factors_", 1.0 * U / 1_000_000, True,
    (600 * 10 / 532) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "cbx2_h2a_factors_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=available).named("cbx2_h2a_factors_nuclear_access"),
    Access(pool=precursor).named("cbx2_h2a_factors_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("cbx2_h2a_factors_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("cbx2_h2a_factors_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

"""Translation and nuclear delivery of human SUZ12.

PMIDs 18628979 and 16712789. Use free nuclear SUZ12 available for SUMO-related
binding or WDR77 association. Do not assume that translating one chain supplies a
whole assembled PRC2 particle.

Only the separate free SUZ12 pool arrives here. It can compete for PIAS2 or WDR77.
l04_suz12_mep50 owns the allocation. Keep the preassembled common partner cohort
separate.

UniProtKB Q15022, 739 residues. Matching RefSeq Select NM_015355.4. Human Protein
Atlas hepatocytes, ENSG00000178691, 59.7 nCPM. Use one representative message per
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
from runs.contributions.l07_suz12 import client as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "suz12_polycomb_precursor", U)
entry, decay, translation, start = translated_product(
    "suz12_polycomb_", 59.7 * U / 1_000_000, True,
    (600 * 10 / 739) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "suz12_polycomb_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=precursor).named("suz12_polycomb_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("suz12_polycomb_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("suz12_polycomb_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

"""Translation and nuclear delivery of human MTF2.

Complex Portal CPX-2320. MTF2 is a Polycomb-like partner, not the catalytic subunit.
Its proposed membership with EZH1 here is inferred. See also doi
10.1038/s41588-018-0134-8 for a role in recruitment.

Feed the existing free Q9Y483 partner of EZH1. Capture protects one chain until
disassembly or partner exchange. Free MTF2 alone cannot write a histone mark.

UniProtKB Q9Y483, 593 residues. Matching RefSeq Select NM_007358.4. Human Protein
Atlas hepatocytes, ENSG00000143033, 32.4 nCPM. Use one representative message per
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
from runs.nuclear_inventory import specific1 as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "mtf2_polycomb_precursor", U)
entry, decay, translation, start = translated_product(
    "mtf2_polycomb_", 32.4 * U / 1_000_000, True,
    (600 * 10 / 593) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "mtf2_polycomb_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=available).named("mtf2_polycomb_nuclear_access"),
    Access(pool=precursor).named("mtf2_polycomb_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("mtf2_polycomb_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("mtf2_polycomb_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

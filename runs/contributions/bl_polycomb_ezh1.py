"""Translation and nuclear delivery of human EZH1.

Complex Portal CPX-2320, PMID 19026781. Consider full-length, nuclear-competent
EZH1. PRC2 assembly may convert it to a chromatin writer. Avoid assuming all EZH1
isoforms take this path (doi 10.1038/nsmb.3392).

Nuclear delivery supplies the same EZH1 used by assemble_2320. Only the assembled
complex can feed mark_2320. Its supply of MTF2 and the common partner set still
limit assembly.

UniProtKB Q92800, 747 residues. Matching RefSeq Select NM_001991.5. Human Protein
Atlas hepatocytes, ENSG00000108799, 15.6 nCPM. Use one representative message per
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
from runs.nuclear_inventory import free1 as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "ezh1_polycomb_precursor", U)
entry, decay, translation, start = translated_product(
    "ezh1_polycomb_", 15.6 * U / 1_000_000, True,
    (600 * 10 / 747) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "ezh1_polycomb_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=available).named("ezh1_polycomb_nuclear_access"),
    Access(pool=precursor).named("ezh1_polycomb_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("ezh1_polycomb_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("ezh1_polycomb_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

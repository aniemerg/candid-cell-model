"""Translation and nuclear delivery of human EPOP.

PMID 29499137 and doi 10.1038/s41467-025-68280-5 support a SUZ12 contact. Consider
the free chain available for PRC2.1 accessory exchange, including competition with
PALI1. A reference value of zero supplies no new RNA under that scenario. Model
conditional delivery and the loss of any free chain released from pre-existing
material.

The reference RNA level is zero in this scenario. Incoming chains, if supplied,
would join the free EPOP released during PALI1 exchange. Loss of free EPOP competes
with reassociation through the existing allocation. No assembled particle is
degraded in this step.

UniProtKB A6NHQ4, 379 residues. Matching RefSeq Select NM_001130677.2. Human Protein
Atlas hepatocytes, ENSG00000273604, 0 nCPM. Use one representative message per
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
from runs.contributions.l07_suz12_pali1 import epop as available
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


precursor = cell.stock(cytosol, "epop_polycomb_precursor", U)
entry, decay, translation, start = translated_product(
    "epop_polycomb_", 0.0 * U / 1_000_000, True,
    (600 * 10 / 379) / T, precursor,
)
start[precursor] = 0 * U
ready = cell.stock(cytosol, "epop_polycomb_ready", U)
start[ready] = 0 * U
parts = (
    entry, decay, translation,
    Access(pool=precursor).named("epop_polycomb_precursor_access"),
    degradation(precursor, 0.05 / T, source=__doc__),
    Delivery(incoming=precursor, ready=ready, speed=2 / T).named("epop_polycomb_mature"),
    Delivery(incoming=ready, ready=available, speed=2 / T).named("epop_polycomb_entry_nuclear"),
    degradation(available, 0.005 / T, source=__doc__),
)

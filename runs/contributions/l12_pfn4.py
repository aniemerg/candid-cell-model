"""PFN4 is a fourth claimant on the shared actin monomer pool.

Q8NHR9 (UniProtKB 2026_04) PFN4, profilin-4: cytoplasm; GO:0003785 enables
actin monomer binding (IBA); GO:0005938 is_active_in cell cortex (IBA);
function lead "involved in male fertility"; entry reference PMID:19419568.
Both GO lines are ancestral inferences across the profilin family rather
than assays on this protein, which is the honest basis for what is coded:
the family contact with a G-actin monomer, and nothing about the fertility
phenotype, which has no partner in this record.

Already present, and what this adds. l01_pfn2 implements the profilin
contact as ProfilinTwoCapture, one free profilin taking one monomer from
the shared `actb_protein` pool of runs.expression_inventory and returning
it on release, with PFN1 named there as the 1/(U T) reference and PFN2 set
below it. PFN4 is added as a further claimant on that same pool rather
than with a monomer pool of its own, so what another component sees is
straightforward: a monomer held by PFN4 is not available to the
polymerization and elongation routes that draw on `actb_protein`, or to
PFN2, and release hands it back. The pool keeps its declaration, starting
amount and policy with its owner and gets none here.

Units and provenance. Measured: nothing. No affinity, copy number or
half-life for PFN4 is available in this cell, and the hepatocyte tables in
shared-cell/evidence do not list it. Borrowed: the 0.2/(U T) capture and
2 T residence of the PFN2 contact, used unchanged, because no affinity
ranking for PFN4 against the other profilins is in this record; if the
reported weaker actin binding of the testis profilins is quantified, this
rate is the one to change. Assumed: one monomer per PFN4, as for PFN2, and
the effective supply and loss below, since PFN4 has no transcript here.
PFN4 is testis-expressed, so like the other tissue-restricted cohorts in
this cell its supply starts at zero and the default run is unchanged; the
cohort records that the protein is absent here rather than that its
contact does not exist.

No lipid contact is given to it: l01_pfn2 pairs PFN2 with PIP2 on a
separate record, and this entry reports none for PFN4, so leaving it out
marks a missing step rather than a zero.

Illustrative comparison, not a prediction. Raise PFN4 supply from zero at
fixed PFN2 and compare the two profilin-monomer complexes and the free
monomer pool. Implemented and parse-checked only; not imported, compiled
or exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pfn2 import ProfilinTwoCapture
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Profilin4Capture(ProfilinTwoCapture):
    source = (
        "GO:0003785 (IBA) gives the family contact and no rate. Keep the "
        "PFN2 capture and residence so the profilins compete on amount "
        "alone, and assume one monomer per PFN4, returned whole."
    )


free = cell.stock(cytosol, "cytosolic_pfn4", U)
bound = cell.stock(cytosol, "pfn4_actb_monomer", U)
# Owned here: both pools, one supply, one loss, and the one policy the free
# cohort needs because capture and the loss both spend it.
parts: tuple[Component, ...] = (
    Profilin4Capture(receptor=free, sites=actb_protein, occupied=bound).named("l12_pfn4_monomer"),
    Access(pool=free).named("l12_pfn4_access"),
    synthesis(free, 0 * U / T, source="Optional testis PFN4 supply, raised by the comparison."),
    degradation(free, 0.05 / T, source="Assumed 20 T free lifetime, as the other optional cohorts."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

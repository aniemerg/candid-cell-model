"""Degradation of the ubiquitinated TGF-beta receptor complex, against
deubiquitination of the same pool.

R-HSA-2169046 (Reactome human release 99, "Degradation of TGF-beta
receptor complex", BlackBoxEvent, event references PMID 15496141,
PMID 11278251, PMID 11163210). A BlackBoxEvent fixes the inputs and
outputs, not an equation, so every coefficient below is borrowed or
assumed and labelled.

The open end this closes. l09_nedd4l_smad7 already brings NEDD4L to
SMAD7, docks that pair on active TGFBR1 from l10_tgfbr1, and tags it,
ending in the dual-tagged `ub_nedd4l_ub_smad7_tgfbr1` complex. That
species has no consumer in the cell: tagging is modelled and its
consequence is not. This element consumes it.

What another component sees. Destruction runs through the finite
cytosolic proteasome capacity of l09_turnover, which the ACTB cohort
(l09_turnover), the ERAD clients (l09_erad) and the FEM1A clients
(l09_fem1a) also queue for, so a receptor cohort entering the queue
lowers the slots available to them while it is being processed, and
hands each slot back on completion.

The question's competition, and the released partners. The tagged
complex has two fates here. Destruction consumes the whole complex:
receptor, SMAD7 and the ubiquitinated ligase go together, as
R-HSA-2169050 retains SMAD7 with the receptor, so nothing is handed
back to the next consumer except peptide material and the freed
proteasome slot. Deubiquitination returns the intact complex to the
untagged `nedd4l_smad7_tgfbr1` pool, where l09_nedd4l_smad7 can tag
it again or let it escape, which is the reuse route that competes
with destruction. The amount of receptor available downstream is set
by the ratio of the two, not by tagging alone.

Two honest leaks, both replaceable. Ubiquitin removed on the rescue
arm is not credited back to the charged donor pool of
l09_smurf1_smad7, because recharging needs E1, E2 and ATP that this
element does not own. And receptor complexes also leave by the
lysosomal route after SMURF/NEDD4L tagging; this element pools both
destinations into one proteasomal flow, which overstates proteasome
occupancy by whatever the lysosomal share is. Splitting the two needs
a lysosomal compartment the cell does not yet have.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_nedd4l_smad7 import held, second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChainRemoval(Component):
    """Deubiquitination of the tagged receptor complex.

    USP15 opposes SMURF/NEDD4L action on the activated TGF-beta
    receptor and restores signalling competence, which is why the
    tagged complex is a branch point rather than a one-way queue
    (PMID 22344301, human and mouse cells; identity borrowed, this
    element declares no USP15 stock). `removal` is therefore an
    effective first-order rate that absorbs deubiquitinase
    abundance, its affinity for this complex and the removal of both
    chains in one step. 0.2 per T, a 5 T mean residence of the
    dual-tagged pool, is assumed and is the first number to replace
    when a nuclear or cytosolic DUB is given its own stock. Setting
    it to zero recovers the pure destruction case, which is the
    comparison this element is built for.
    """

    source = __doc__
    tagged: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    removal = parameter(0.2 / T, nonnegative=True)
    revert = flow(source=tagged, target=restored, rate=removal * tagged, publish_total=True)


occupied = cell.stock(cytosol, "proteasome_tgfbr_complex", U)
products = cell.stock(cytosol, "tgfbr_complex_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    ChainRemoval(tagged=second, restored=held).named("l09b_tgfbr_chain_removal"),
    # Delivery borrows the 0.5 per U per T soluble-cohort encounter of
    # l09_erad; Process keeps the 0.75 per T completion of l09_turnover and
    # hands the slot back. Peptide material is counted in parent complex
    # equivalents, with no claim about peptide number or length.
    Delivery(extracted=second, available=p.free, occupied=occupied).named("l09b_deliver_tgfbr"),
    p.Process(bound=occupied, free=p.free, products=products).named("l09b_process_tgfbr"),
)
# Illustrative start: both new pools empty, so the whole cohort is fed by
# the tagging chain in l09_nedd4l_smad7. The shared cytosolic proteasome
# capacity keeps its starting amount in l09_turnover; this element only
# draws on it. Compare the peptide equivalents and the restored complex
# with the removal rate at zero.
start: dict[Stock, Quantity] = {occupied: 0 * U, products: 0 * U}

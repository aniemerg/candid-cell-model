"""Give HHIP a maker from a GLI1-occupied promoter, which closes the
hedgehog negative feedback this cell had every piece of but the gene.

Reactome R-HSA-5635850 "GLI1 binds HHIP gene, PTCH2 gene and BOC gene
promoters" (human release 99, in R-HSA-5635851 GLI proteins bind promoters
of Hh responsive genes to promote transcription).

Measured context. PMID 18832070 (Vokes et al., Genes Dev 2008), PMID
17442700 (Vokes et al., Development 2007) and PMID 20460306 (Lee et al.,
PNAS 2010) are the GLI occupancy and target-gene surveys behind
this event; they establish HHIP, PTCH2 and BOC as GLI-bound targets and
give direction, not rates. The HHIP protein's own evidence is already in
this cell: PMID 19561611 behind l12_hhip for the ectodomain and the
comparable HHIP and PTCH1 affinities for mammalian hedgehog ligands.
Nothing here reports an occupancy or a rate, so the contact and output
scales are borrowed from the GLI1 promoter arm of l01_gli3.

Which of the three genes, and why only one. HHIP is the one whose product
this cell already uses: l12_hhip holds externally accessible HHIP and
partitions DHH between it and apposed PTCH1, and l02_hhip_shh and
l02_hhip_ihh trap SHH and IHH on the same inhibitor pool. That pool had
no source, so the shielding ran off a supplied pulse. PTCH2 and BOC have
no stocks here and would each need their own receptor biology first:
unknown, not zero, and separate work.

What this closes. Active nuclear GLI1, the pool l07_gli1_sufu declares and
allocates, occupies an HHIP promoter cohort, the occupied site takes the
same small background Pol II completion share the GLI1 promoter arm uses,
and the message is translated on the shared ribosomes into externally
accessible HHIP. More GLI1 therefore means more HHIP, more DHH, SHH and
IHH shielded away from apposed PTCH1, and less ligand reaching the
receptor that starts the pathway again. Since the pool now has a maker it
also gets its first loss, as l04_gfap_erbb4 did for GFAP; without one a
running gene would fill it without bound. The shielded complexes keep no
loss, as there is no rate for their turnover.

Which free partner becomes limiting. Nuclear GLI1, shared with its own
intronic autoregulatory element in l07_gli1_sufu and with SUFU retention
there, so an HHIP promoter occupied here is GLI1 not reinforcing its own
gene. Its one allocation policy stays with its declaration, and the
externally accessible HHIP pool keeps the one it already has for the
second claim l02_hhip_shh makes on it, which now also covers the loss
added here.

What is lumped. Translation delivers straight into the externally
accessible pool: ER insertion, GPI anchoring and secretory delivery are
absorbed, which is a real shortcut next to the explicit ER and COPII route
l01_wdr11 gives PTCH1, and it is the first thing to replace. The promoter
cohort is supplied at the 0.01 U scale of the GLI1 promoter and starts
empty of occupancy; GLI1 itself starts at zero in its owner, so in a cell
with no hedgehog input nothing here runs.

Supply the promoter and compare hhip_mrna, external HHIP, the shielded
ligand complexes, apposed PTCH1 and the GLI1 intronic element across a
GLI1 pulse. Illustrative, not a prediction. Implemented and parsed only,
not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_gli3 import GliMessage, GliPromoter
from runs.contributions.l07_gli1_sufu import nuclear as gli1
from runs.contributions.l12_hhip import hhip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class HhipPromoter(GliPromoter):
    source = (
        "PMID 18832070 and PMID 17442700 place HHIP among the GLI-bound "
        "targets. One activator unit per promoter with the same borrowed "
        "nuclear encounter and residence as the GLI1 promoter arm of "
        "l01_gli3. GLI1 here is the activator form; the GLI3 repressor "
        "arm on this gene is not modelled."
    )


class HhipMessage(GliMessage):
    source = (
        "PMID 18832070, direction only. Same 0.01 U background Pol II "
        "weight per occupied site as the GLI1 promoter arm, with rapid "
        "processing and export."
    )


site, occupied = (cell.stock(nucleus, key, U) for key in (
    "hhip_promoter", "hhip_promoter_gli1",
))
message, inactive, busy = (cell.stock(cytosol, "hhip_" + key, U)
                           for key in ("mrna", "inactive_mrna", "ribosomes"))
# Nuclear GLI1 keeps its one policy in l07_gli1_sufu, externally accessible
# HHIP its own in l12_hhip, which now covers the loss added here, and the
# ribosome pool its own. The two promoter states each have one draw.
parts: tuple[Component, ...] = (
    HhipPromoter(activator=gli1, site=site, occupied=occupied).named("l04b_hhip_gli1_promoter"),
    HhipMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("l04b_hhip_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04b_hhip_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=hhip).named("l04b_translate_hhip"),
    degradation(hhip, 0.1 / T,
                source="External HHIP now has a maker, so it gets one loss. No measured "
                       "clearance rate is available; borrow the 10 T pericellular scale used here."),
)
# One promoter cohort at the GLI1 promoter scale, with occupancy empty.
start: dict[Stock, Quantity] = {
    site: 0.01 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U, busy: 0 * U,
}

"""Put FOXO1 on the G6PC1 insulin response sequences beside FOXO3, on the
same element and into the same message.

Reactome R-HSA-9623192 "G6PC gene expression is stimulated by
FOXO1,FOXO3,FOXO4,FOXO6" (human release 99, BlackBoxEvent, in
R-HSA-9615017 FOXO-mediated transcription of oxidative stress, metabolic
and neuronal genes), whose listed regulators are FOXO4 (P98177), FOXO6
(A8MYZ6) and PPARGC1A (Q9UBK2) besides the two named FOXOs.

Measured context. PMID 16840535 (Onuma et al., Mol Endocrinol 2006,
fusion genes and gel retardation) reports two adjacent insulin response
sequences in the glucose 6-phosphatase catalytic subunit promoter that
bind FOXO1a (FKHR) and FOXO3a (FKHRL1), with binding correlating with
the inhibition of basal transcription by insulin: FOXO1 is measured on
this element, not inferred from the family. PMID 11779849 (Yang et al.,
J Biol Chem 2002, HepG2) finds an AFX (FOXO4) splice variant acting
through the same sequences, repressed by insulin and by active PKB.
Neither paper gives an occupancy, a rate or a fold change.

What this adds. l07_foxo3_g6pc already carries the FOXO3 arm of this
event (R-HSA-9623168) on element states it declares, and states there
that FOXO1 had no stock in this cell. l04_foxo1_cbp has since declared
nuclear available FOXO1 as an optional input with CREBBP pairing, so
the factor the same paper measured on this promoter can now sit on it.
This file adds only that second arm: the binding, its Pol II completion
share and the same NuRD exclusion, with no new element, message, enzyme
or supply. The two arms share one pooled footprint, so FOXO1 and FOXO3
compete for the same sites instead of each having a private promoter.
FOXO4, FOXO6 and the PPARGC1A coactivator stay unassigned: nuclear
FOXO4 exists here only as the T447p T451p form of l07_rala_foxo4, FOXO6
has no stock, and PGC-1alpha appears only inside named promoter
complexes with no free nuclear pool to draw on. Those are unknown, not
zero, and each needs its own owner.

What is reused, and what another component sees. Free FOXO1 is shared
with its CREBBP pair and the CDKN1A site in l04_foxo1_cbp, so an element
occupied here is FOXO1 withheld from those, and the CREBBP pool and p21
output both respond. The vacant element is shared with the FOXO3 arm,
whose occupancy falls as FOXO1 takes sites, and its one allocation
policy is added with its declaration in l07_foxo3_g6pc for this second
draw. The RNA joins the single G6PC1 message of l07_ncoa2_g6pc, so
decay, translation and the ER enzyme stay with their owners, and more
enzyme hydrolyses more ER glucose 6-phosphate. Insulin acts only through
the existing FOXO routes, as in the FOXO3 arm: no insulin stock is read.

Assumed and borrowed. One FOXO1 per effective element absorbs the two
adjacent sequences, as for FOXO3. The open-gated 1/(U T) capture and 2 T
residence are borrowed from that arm, and the completion share from
l04_mnt. Free FOXO1 starts at zero with zero supply in its owner, so
this arm, like the FOXO3 one, is conditional on a run that supplies the
factor; the element itself also starts empty, which keeps the whole
event conditional on a hepatic nucleus. Illustrative, not a prediction.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_g6pc_tcf19 as basal, l07_ncoa2_g6pc as gene, transcription as tx
from runs.contributions.l04_foxo1_cbp import foxo1
from runs.contributions.l07_foxo3_g6pc import IrsBinding, IrsExclusion, IrsOutput, vacant
from runs.nuclear_inventory import cell, nucleus


class Foxo1IrsBinding(IrsBinding):
    source = (
        "PMID 16840535 shows FOXO1a binding these sequences alongside "
        "FOXO3a. Same pooled footprint, open-gated 1/(U T) capture and "
        "2 T residence as the FOXO3 arm, with no measured difference "
        "between the two factors to justify separate scales."
    )


class Foxo1IrsOutput(IrsOutput):
    source = "PMID 16840535, direction only. One G6PC1 RNA per allocated completion, as for FOXO3."


class Foxo1IrsExclusion(IrsExclusion):
    source = "Apply the l07_g6pc_tcf19 NuRD exclusion to this arm as to the FOXO3 and RORA arms."


bound = cell.stock(nucleus, "g6pc1_irs_foxo1", U)
output = Foxo1IrsOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=bound, message=gene.message).named("l04b_g6pc1_foxo1_output")
# Available FOXO1 keeps its one policy in l04_foxo1_cbp and the vacant
# element gains its one policy with its declaration in l07_foxo3_g6pc.
# This occupied state is drawn only by its own release, and this control
# is the only one on this output.
parts: tuple[Component, ...] = (
    Foxo1IrsBinding(free=foxo1, vacant=vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("l04b_g6pc1_foxo1_binding"),
    output,
    Foxo1IrsExclusion(supply=output.transcribe, free=basal.vacant, occupied=basal.held,
                      blocked=basal.bound).named("l04b_g6pc1_foxo1_exclusion"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}

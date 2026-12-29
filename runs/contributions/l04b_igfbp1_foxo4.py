"""Let the JNK-marked nuclear FOXO4 of this cell sit on the IGFBP1
insulin response element, so a Ral and JNK input reaches secreted IGFBP1.

Reactome R-HSA-9623427 "IGFBP1 gene expression is stimulated by
FOXO1,FOXO3,FOXO4" (human release 99, BlackBoxEvent, in R-HSA-9615017
FOXO-mediated transcription of oxidative stress, metabolic and neuronal
genes), which lists FOXO4 (P98177) among its regulators.

What this adds. l07_foxo3_igfbp1 built the FOXO3 arm of this event and
the whole route from the element through SEC61, COPII and the Golgi to
secreted phosphorylated IGFBP1 that holds IGF1, and it recorded that
nuclear FOXO4 existed here only as a JNK-marked form and was therefore
left out, as l07_foxo3_cdkn1a, l07_foxo3_smad3 and l07_foxo3_g6pc also
record. That form is l07_rala_foxo4.foxo4_t447p_t451p, and until now its
only use was a read term in the joint catalase control. This file gives
it its first promoter contact, on the element the event names, with no
new gene, message, carrier or secretory step.

Measured context. PMID 11779849 (Yang et al., J Biol Chem 2002, HepG2)
characterises an AFX (FOXO4) splice variant with altered activity on the
insulin response sequences these promoters carry, which is why FOXO4 is
annotated on this event. PMID 10217147 (Kops et al., Nature 1999) shows
protein kinase B phosphorylating AFX and inhibiting its transcriptional
activity, and finds residual PKB-independent phosphorylation requiring
Ras signalling to the Ral GTPase, the axis l07_rala_foxo4 implements.
PMID 10913147 (Hall et al. 2000) and PMID 10358014 (Tang et al. 1999)
are the FKHRL1 and FKHR evidence the FOXO3 arm already carries. None of
the four reports an occupancy, an affinity or a rate, so the binding
scales here are borrowed from the FOXO3 arm and the relative strength of
FOXO4 against FOXO3 on this element is assumed equal, not measured.

Which form, and what the absence of a form stands for. The nuclear pool
read here carries the T447 and T451 marks that JNK places (the evidence
cited in l07_rala_foxo4), which is the accumulating, active nuclear form
in that module, not the PKB-inhibited one: the PKB phosphorylation of
Kops et al. is represented only by how little nuclear FOXO4 exists,
since this cell has no phospho-FOXO4 species for the inhibitory sites
and no FOXO4 nuclear export step. Unphosphorylated nuclear FOXO4 and
FOXO1 on this element are unknown here, not zero; the FOXO1 arm now has
a stock in l04_foxo1_cbp and is the obvious next addition, with its own
owner.

What another component sees. The element is shared with the FOXO3 arm,
so the two factors compete for one pooled footprint and FOXO3 occupancy
falls as FOXO4 takes sites; its one allocation policy is added with its
declaration in l07_foxo3_igfbp1 for this second draw. Nuclear FOXO4 is
withheld from the joint catalase control in l07_rala_foxo4 while it is
bound, so CAT output and IGFBP1 output now trade against each other. The
RNA joins the single IGFBP1 message, so decay, SEC61 entry, COPII
budding, secretion and pericellular clearance all stay with their owner,
and more message means more secreted phosphorylated carrier, less free
IGF1 and less IGF1R capture. The new part of that is the input: IGFBP1
production here no longer depends only on how much FOXO3 escapes YWHAZ
export, but also on RalA-GTP, JIP1 and JNK activity through
l08_ralgps1, l11_lzk and l12_mlk3.

Conditional, as the FOXO3 arm is: the element and nuclear FOXO4 both
start empty, so nothing happens without a supplied hepatic element and
an active Ral and JNK input. Supply 0.001 U of element and compare free
IGF1, IGF1R capture and inducible CAT RNA at high and low nuclear
FOXO4. Illustrative, not a prediction. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l07_foxo3_igfbp1 import IgfbpOutput, IreBinding, message, vacant
from runs.contributions.l07_rala_foxo4 import nuclear
from runs.nuclear_inventory import cell, nucleus


class Foxo4IreBinding(IreBinding):
    source = (
        "PMID 11779849 for FOXO4 acting through these insulin response "
        "sequences. Pool the element as the FOXO3 arm does, one FOXO4 "
        "per footprint, with the same open-dependent 1/(U T) capture and "
        "2 T residence. No measured difference between the two factors "
        "on this element justifies separate scales. The bound factor "
        "keeps its T447 and T451 marks and is returned with them."
    )


class Foxo4IreOutput(IgfbpOutput):
    source = "PMID 11779849, direction only. One IGFBP1 RNA per allocated completion, as for FOXO3."


bound = cell.stock(nucleus, "igfbp1_ire_foxo4", U)
# Nuclear FOXO4 has this one consuming draw and keeps its declaration in
# l07_rala_foxo4; the vacant element gains its one policy with its
# declaration in l07_foxo3_igfbp1. This occupied state is drawn only by
# its own release, and the message keeps its owner's controls.
parts: tuple[Component, ...] = (
    Foxo4IreBinding(free=nuclear, vacant=vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("l04b_igfbp1_foxo4_binding"),
    Foxo4IreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=message).named("l04b_igfbp1_foxo4_output"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}

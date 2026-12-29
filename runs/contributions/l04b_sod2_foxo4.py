"""Let the redox-driven nuclear FOXO4 of this cell occupy the SOD2
element beside FOXO3, so oxidative stress raises MnSOD supply.

Reactome R-HSA-9617833 "SOD2 gene expression is stimulated by FOXO4,
FOXO3 and FOXO1" (human release 99, BlackBoxEvent, in R-HSA-9615017
FOXO-mediated transcription of oxidative stress, metabolic and neuronal
genes), which names FOXO4 (P98177) first among its regulators.

Measured context. PMID 21536589 (Araujo et al., Hum Mol Genet 2011) is
the FOXO4 evidence and it is specific: in human lymphoblastoid cells,
and consistent with pontine tissue, oxidative stress drives FOXO4 to the
nucleus and onto the SOD2 gene promoter and raises SOD2 expression, and
cells with reduced FOXO4 promoter binding fail to upregulate SOD2 under
oxidative stress and make more reactive oxygen species. PMID 12239572
(Kops et al., Nature 2002) is the FOXO3 evidence the existing arm
carries. No promoter occupancy, affinity, rate or fold is reported in
either, so the scales here are borrowed from the FOXO3 arm and FOXO4 is
assumed equally competent on the element, which is not measured.

What this adds, and why it is conditional. l07_foxo3_sod2 built the
FOXO3 arm, the element states and the induced message that scales the
single SOD2 supply of l03_sod2, and recorded which regulators it had to
leave out. FOXO4 was one of them: nuclear FOXO4 exists in this cell only
as the T447p T451p form of l07_rala_foxo4, which RalA-GTP, JIP1 and JNK
produce from a redox-permissive cohort. That is exactly the input Araujo
et al. measured, so this arm carries the paper's oxidative-stress
condition through the species the cell already has: with no redox or Ral
input there is no nuclear FOXO4 and this element stays empty, however
much SOD2 element is supplied. No new gene, message, enzyme, supply or
loss is introduced, and the supply control stays single and with its
owner.

What is left out. Araujo et al. show ATXN3 interacting with FOXO4 and
co-binding the SOD2 promoter, with ATXN3 knockdown repressing SOD2, so
the measured complex is a pair. This cell's only ATXN3 is the
lysosome-facing active cohort of l01_atxn3, defined there as the
fraction accessible to Rheb, with no nuclear form and no owner for the
whole protein; drawing a nuclear cofactor out of that pool would
conflate two cohorts. The cofactor is therefore unknown here, not zero,
and the right fix is an owner for total ATXN3 with a partition between
the lysosomal and nuclear fractions, after which this binding should
take one ATXN3 as well as one FOXO4. FOXO1 on this element is likewise
unknown, not zero, though l04_foxo1_cbp now gives it a stock. The SIRT1
and SIRT3 routes among the event's other references (PMID 27547294,
PMID 24040102) also stay out: this cell has SIRT1, matrix SIRT3 and a
nuclear acetyl-FOXO3 state, but no deacetylase acting on any FOXO.

What another component sees. The element is shared with the FOXO3 arm,
so the two factors compete for one pooled footprint and FOXO3 occupancy
falls as FOXO4 takes sites; its one allocation policy is added with its
declaration in l07_foxo3_sod2 for this second draw. Nuclear FOXO4 now
has two promoter draws, this one and the IGFBP1 element of
l04b_igfbp1_foxo4, so its one policy is added with its declaration in
l07_rala_foxo4; while it is bound here it is also withheld from the
joint catalase control there, which makes SOD2 and catalase induction
trade against each other on one factor. The RNA joins the existing
induced SOD2 message, whose decay and supply control stay with their
owner, so more occupancy means more resting Mn(III) sites, faster
dismutation of matrix superoxide and more peroxide and oxygen for the
matrix peroxide routes, diluting the SIRT3 Lys68 cohort of
l03_sirt3_sod2 rather than changing it.

Supply 0.001 U of element and compare matrix superoxide, peroxide and
inducible CAT RNA with the Ral and JNK input on and off at fixed
radical production. Illustrative, not a prediction. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l07_foxo3_sod2 import SodElement, SodOutput, message, vacant
from runs.contributions.l07_rala_foxo4 import nuclear
from runs.nuclear_inventory import cell, nucleus


class Foxo4SodElement(SodElement):
    source = (
        "PMID 21536589 for FOXO4 binding the human SOD2 promoter under "
        "oxidative stress. Pool the element as the FOXO3 arm does, one "
        "FOXO4 per footprint, with the same open-dependent 1/(U T) "
        "capture and 2 T residence. The bound factor keeps its T447 and "
        "T451 marks and is returned with them. The ATXN3 cofactor the "
        "same paper reports is not represented, see the module note."
    )


class Foxo4SodOutput(SodOutput):
    source = (
        "PMID 21536589, direction only. One induced SOD2 RNA per "
        "allocated completion, into the same induced message as the "
        "FOXO3 arm, whose name predates this second input."
    )


bound = cell.stock(nucleus, "sod2_foxo_element_foxo4", U)
# The vacant element and nuclear FOXO4 each gain their one policy with
# their declarations, in l07_foxo3_sod2 and l07_rala_foxo4. This occupied
# state is drawn only by its own release, and the induced message keeps
# its owner's decay and supply control.
parts: tuple[Component, ...] = (
    Foxo4SodElement(free=nuclear, vacant=vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("l04b_sod2_foxo4_binding"),
    Foxo4SodOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=message).named("l04b_sod2_foxo4_output"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}

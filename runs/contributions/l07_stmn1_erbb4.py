"""The ERBB4 s80 fragment drives STMN1, and stathmin takes tubulin dimers.

R-HSA-9612445: STMN1 gene expression is stimulated by ERBB4s80. Its
reference is PMID 24829397.

Measured, human mammary epithelial cells, by profiling. Wali 2014
(PMID 24829397, Mol Cancer Res) expressed four ERBB4 JM-a isoforms,
full length and the soluble intracellular domains CYT-1 and CYT-2, in
isogenic MCF10A cells and profiled transcription: full length and ICD
CYT-2 promoted proliferation and invasion while CYT-1 suppressed
growth, and the profiling revealed ERBB4-regulated transcripts
including proteases, YAP/Hippo targets, mevalonate and cholesterol
genes and cytokines. The abstract names those groups rather than
STMN1, so for this gene the support is Reactome's reading of the full
transcript list plus that paper's demonstration that the soluble
intracellular domain regulates transcription in human epithelial
cells. No element, occupancy or fold change is available, and the
element here is asserted in the shape Reactome gives.

An isoform caveat that matters. The paper's point is divergence
between CYT-1 and CYT-2, which act oppositely on growth. This cell has
one s80 species, declared in l07_erbb4_s80_esr1 and already used for
ESR1 coactivation and, with TAB2 and N-CoR, for GFAP silencing in
l04_gfap_erbb4. Driving STMN1 from that one pool therefore pools two
isoforms whose measured effects differ, and if the regulation belongs
to one of them this overstates it. That is unresolved, not zero.

Model, reusing what the GFAP route established. One s80 fragment takes
one STMN1 promoter with the open-dependent 1/(U T) encounter and 2 T
residence of the other single sites in this cell, and the occupied
promoter takes the small l04_mnt completion share with processing and
export folded into template arrival, exactly as the open GFAP promoter
does. Allocate 0.001 U of the 1 U background locus weight, the figure
the other single promoters use; it absorbs the unmeasured Pol II share
of this gene. Then the standard message decay and ribosome loading
carry it to the binding-competent stathmin pool.

One owner for a pool that had neither. l10_stmn1 declared
binding-competent stathmin and started it at zero with no source and
no loss, describing itself as a closed binding cohort, so the
sequestration it models could only run on a hand-set amount. This file
owns the source and the loss now: translation into the cytosolic pool,
with no separate maturation step, and a 10 T free lifetime borrowed
from the free transcription factors of this cell, since no stathmin
half-life was mapped to T. Phosphorylation, which switches stathmin
off and which l10_stmn1 explicitly leaves out of its pulse, is still
not modelled, so every translated molecule counts as competent, which
is an upper bound. The sharing policy the second draw now needs was
added in l10_stmn1, the owner of the stock.

What another component sees. The occupied promoter withdraws one s80
from the ESR1 pair of l07_erbb4_s80_esr1 and from the TAB2:N-CoR
repressor complex that silences GFAP, so more STMN1 means less of
both; the output draws productive Pol II against the ACTB and ALDH2
background and the message draws the shared ribosome pool. Then each
competent stathmin sequesters two soluble tubulin dimers into a
nonpolymerizing complex in l10_stmn1, withdrawing them from the
l06_ift74 polymer and from the loaded intraflagellar trains and
ciliary repair that depend on it. So the ERBB4 fragment now reaches
microtubule supply, and the comparison that file was built for, no
stathmin against 0.25 U, is driven by the receptor fragment instead of
by a number.

Conditional on a context that releases the fragment: s80 comes from
regulated proteolysis in l07_erbb4_s80_esr1 and is absent by default,
so no STMN1 is made in the generic baseline and the closed tubulin
cohort of l10_stmn1 behaves as before. Compare an s80 pulse with none
at fixed soluble tubulin, and follow the message, competent and
tubulin-loaded stathmin, soluble dimers and polymer, and the ESR1 pair
and GFAP repressor complex that lose the fragment. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l10_stmn1 as target, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_erbb4_s80_esr1 import s80
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Stmn1Site(PromoterBinding):
    source = (
        "PMID 24829397 places STMN1 among the transcripts the soluble "
        "ERBB4 intracellular domain regulates. One fragment per "
        "promoter. Borrow the open-dependent 1/(U T) encounter and 2 T "
        "residence of the GFAP and other single sites. Not measured."
    )


class Stmn1Output(MNTTemplate):
    source = (
        "PMID 24829397, direction only. The small l04_mnt completion "
        "share per occupied promoter, with rapid processing and export, "
        "as at the open GFAP promoter of l04_gfap_erbb4."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in ("stmn1_erbb4_vacant", "stmn1_erbb4_s80"))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "stmn1_mrna", "stmn1_inactive_mrna", "stmn1_ribosomes",
))
# The s80 fragment keeps its one policy in l07_erbb4_s80_esr1 and the
# binding-competent stathmin pool its own in l10_stmn1, added there for
# the loss below. The vacant element is drawn by fragment capture
# alone, the occupied element by its release alone and the message by
# its decay, so none of those needs a policy.
parts: tuple[Component, ...] = (
    Stmn1Site(free=s80, vacant=vacant, bound=bound, opened=ac.opened,
              closed=ac.closed).named("l07_stmn1_erbb4_binding"),
    Stmn1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("l07_stmn1_erbb4_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_stmn1_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=target.free).named("l07_translate_stmn1"),
    pt.degradation(target.free, 0.1 / T,
                   source="Borrow the 10 T free lifetime this cell uses for free factors. No "
                          "stathmin half-life was mapped to T, and phosphorylated stathmin is "
                          "not separated, so every molecule counts as competent."),
)
# 0.001 U of the 1 U background locus weight, as at the other single
# promoters. Element vacant, nothing made yet.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (bound, message, inactive, engaged)},
}

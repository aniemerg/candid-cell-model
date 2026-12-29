"""Put REST on the VGF silencer element, so the promoter this cell already
activates through CRE and EGR1 can also be held shut.

Reactome R-HSA-9621054 "REST binds the VGF promoter" (human release 99,
in R-HSA-9031628 NGF-stimulated transcription).

Measured context. PMID 25569790 (Moon et al., Neuroreport 2015) is the
direct evidence: transcription of the neuropeptide VGF is regulated by
the neuron-restrictive silencer factor through a neuron-restrictive
silencer element in its promoter. PMID 7871435 (Schoenherr and Anderson,
Science 1995) established NRSF/REST as the coordinate repressor of
neuron-specific genes carrying that element, and PMID 12399542 (Lunyak et
al., Science 2002) and PMID 19061646 (Mulligan et al., Mol Cell 2008)
show the silencing is corepressor-dependent, through CoREST and the
histone-modifying activities it brings. None reports an occupancy,
affinity or rate, so the contact scales are borrowed from the other
single-factor promoter contacts in this cell.

What this adds. l07_egr1_vgf built the activating side of this promoter:
a vacant cohort, a CRE-loaded state and an EGR1-amplified state whose
completions feed the VGF message, SEC61 insertion and signal cleavage.
Nothing could hold the promoter shut. This arm is the silencer element:
free REST takes a vacant promoter and the silenced state templates
nothing, so CRE loading and EGR1 amplification both lose substrate and
VGF message, its ER chain and the cleaved product all fall. The vacant
cohort gains its one allocation policy with its declaration in
l07_egr1_vgf for the draw this adds.

Which free partner becomes limiting. Free nuclear REST, declared and
allocated in l07_znf335_rest, where it is made from its own message and
then captured by CoREST for the LSD1 K4 demethylation reaction. A REST
molecule on this element is one not available for that capture, so
CoREST occupancy and the K4 oxidation it drives fall as VGF silencing
rises, and conversely the ZNF335-driven REST gene sets how much of both
there can be. That trade is the connection this event needed.

Molecular form, and what is left out. The event is REST binding, so the
species here is free REST and the corepressor is not required for
occupancy: CoREST recruitment to REST is already a separate step in
l07_znf335_rest and is not repeated, and no corepressor complex is
assembled on this element. That makes silencing here REST-dependent and
corepressor-independent, which understates the chromatin arm of PMID
12399542 and PMID 19061646; the better form is a second state on this
element holding both REST and CoREST, which belongs with whoever owns
that complex. Silencing is complete while held, an upper bound as in the
other silenced promoters here, and no basal output is assigned to the
silenced state. Whether REST and the CRE complex can occupy the promoter
at once is not resolved by the sources, so they are mutually exclusive
here.

The element cohort and REST both start empty in their owners, so this
arm is conditional in the same way the activating side is: supply the
promoter and a REST input and compare vgf_mrna, the cleaved VGF chain,
the CRE-loaded and EGR1-amplified states and the CoREST-bound REST of
l07_znf335_rest. Illustrative, not a prediction. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_egr1_vgf import vacant
from runs.contributions.l07_znf335_rest import chain
from runs.nuclear_inventory import cell, nucleus


class VgfSilencerElement(PromoterBinding):
    source = (
        "PMID 25569790 for REST regulation of VGF through its silencer "
        "element and PMID 7871435 for the element itself. One REST per "
        "effective element, with the open-dependent 1/(U T) capture and "
        "2 T residence borrowed from the other single-factor contacts "
        "here. No measured occupancy or affinity is available."
    )


silenced = cell.stock(nucleus, "vgf_nrse_rest", U)
# Free REST keeps its one policy in l07_znf335_rest and the vacant VGF
# promoter gains its one policy with its declaration in l07_egr1_vgf for
# the draw this adds. The silenced state is drawn only by its release.
parts: tuple[Component, ...] = (
    VgfSilencerElement(free=chain, vacant=vacant, bound=silenced, opened=ac.opened,
                       closed=ac.closed).named("l04b_vgf_rest_silencing"),
)
start: dict[Stock, Quantity] = {silenced: 0 * U}

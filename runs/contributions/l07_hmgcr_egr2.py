"""EGR2 occupies the HMGCR promoter beside the sterol route.

R-HSA-9621410: HMGCR gene expression, in Reactome's EGR2 and
SOX10-mediated initiation of Schwann cell myelination. Its references
are PMIDs 11394999, 15836632, 21044070 and 9748295.

Measured, and specific to this gene set. Leblanc 2005 (PMID 15836632, J
Neurochem) is titled for the regulation of cholesterol and lipid
biosynthetic genes by Egr2/Krox20 during peripheral nerve myelination,
which is the direction taken here. Jang 2010 (PMID 21044070, same
journal) identified Egr2/Krox20 regulatory targets locus-wide in myelin
genes, and Nagarajan 2001 (PMID 11394999, Neuron) showed EGR2 mutations
from inherited neuropathies inhibiting myelin gene expression
dominant-negatively, which is the loss-of-function side of the same
relation. Pai 1998 (PMID 9748295, J Biol Chem) concerns SREBP isoform
specificity and belongs to the sterol arm this gene already has. None
of them gives an element position, occupancy or fold change for HMGCR
that this model can use as a weight, so the element is asserted in the
shape Reactome gives, with a measured direction behind it. The
dominant-negative mutant forms are not built.

A second input on one promoter, not a second promoter. l04_hmgcr_sre
owns the HMGCR gene: its 0.001 U promoter, the NF-Y contact, the
SREBP1 and SREBP2 states built on that primed site, the induced
message and its decay, and the one supply control that scales the
reductase supply of l10_hmgcs1 by that message. The output here joins
the same message, so the sterol route and the myelination route add on
one transcript and share one decay and one supply owner, exactly as the
PPARgamma element at PLIN2 joins the PPARalpha message in
l07_plin2_pparg. No second supply, no second decay.

Model. One nuclear EGR2 of l04_hoxb3, the pool l01_mpz shares with the
MPZ and GJB1 enhancers, takes the vacant promoter with the
open-dependent 1/(U T) encounter and 2 T residence this cell uses for
its other single sites, and the occupied promoter takes the small
l04_mnt completion share with processing and export folded into
template arrival. Treating the EGR2 occupancy as an alternative to the
NF-Y contact on one footprint is the same single-footprint assumption
l04_hmgcr_sre already makes in giving the gene a single site, and it
means the two routes compete for the promoter rather than stacking on
it; whether EGR2 and NF-Y can in fact co-occupy is not resolved by
these sources.

What another component sees. Each EGR2-occupied promoter is one the
NF-Y contact cannot prime, so the SREBP1 and SREBP2 states that build
on the primed site have less substrate, and each occupancy withdraws
one EGR2 from the MPZ enhancer of l01_mpz, the GJB1 element of
l04b_gjb1_sox10 and the NAB1 and NAB2 masking routes, all drawing the
one EGR2 pool under its policy there. Through the shared message it
then raises the single reductase supply control of l04_hmgcr_sre, so
more ER HMG-CoA reductase in l10_hmgcs1, more mevalonate from
HMG-CoA, and more flux into the sterol route that INSIG2 retention,
the AMPK Ser872 mark and the downstream lanosterol and DHCR7 steps all
act on. So the myelination programme now reaches cholesterol synthesis
through the same enzyme the sterol feedback regulates, which is what
Leblanc reported, and the two inputs meet at one transcript.

Conditional on a Schwann-cell context: EGR2 is made only where the
SOX10 and Oct6 enhancer of l04_pou3f1 supplies it, and that is
optional, so this element adds nothing in the generic baseline and the
sterol arm is unchanged. Compare an EGR2 pulse with none at matched
SREBP input, and follow the occupied and primed promoter, the induced
message, the reductase supply, and the EGR2 that MPZ and GJB1 lose.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_hmgcr_sre as gene, transcription as tx
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.nuclear_inventory import cell, nucleus


class Egr2ReductaseSite(PromoterBinding):
    source = (
        "PMIDs 15836632 and 21044070: Egr2/Krox20 regulates cholesterol "
        "and lipid biosynthetic genes during myelination and occupies "
        "myelin-gene loci. One EGR2 per promoter. Borrow the "
        "open-dependent 1/(U T) encounter and 2 T residence of the other "
        "single sites here. No affinity for this element was found."
    )


class Egr2ReductaseOutput(MNTTemplate):
    source = (
        "PMID 15836632, direction only. The small l04_mnt completion "
        "share per EGR2-occupied promoter, with processing and export "
        "folded into template arrival, as on the sterol route. Basal "
        "output stays in the l10_hmgcs1 supply its owner scales."
    )


bound = cell.stock(nucleus, "hmgcr_egr2", U)
# Nuclear EGR2 keeps its one policy in l01_mpz and its loss in
# l04_pou3f1. The vacant promoter keeps its declaration and start in
# l04_hmgcr_sre, where the policy for this second drawer was added, and
# the induced message its decay and supply control there. The occupied
# state is drawn only by its own release.
parts: tuple[Component, ...] = (
    Egr2ReductaseSite(free=egr2, vacant=gene.site, bound=bound, opened=ac.opened,
                      closed=ac.closed).named("l07_hmgcr_egr2_site"),
    Egr2ReductaseOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=bound, message=gene.message).named("l07_hmgcr_egr2_output"),
)
# No EGR2-occupied promoter at the start.
start: dict[Stock, Quantity] = {bound: 0 * U}

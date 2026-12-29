"""Give the TFAP2A homodimer its own proximal site on the CDKN1A gene, so
AP-2 raises p21 without going through p53.

Reactome R-HSA-8865244 "TFAP2A homodimer binds CDKN1A (p21) gene" (human
release 99, in R-HSA-8866911 TFAP2 (AP-2) family regulates transcription
of cell cycle factors).

Measured context. PMID 8988173 (Zeng et al., Nat Genet 1997) showed AP-2
inhibiting cancer cell growth and activating p21WAF1/CIP1 expression.
PMID 21084835 (Scibetta et al., Cell Cycle 2010) is the one that fixes
the molecular form: in a non-tumourigenic human breast epithelial line
with ChIP, they identify a novel AP-2 binding site in the proximal
CDKN1A promoter that is required for optimal, p53-independent p21
expression, and show that maximal expression needs TFAP2A at two
regions, the proximal AP-2 site and an upstream region near the major
p53 site, with the proximal one mattering more later after induction.
PMID 19798054 (Williams et al., EMBO J 2009) reports the opposite sign
for the family member AP-2gamma (TFAP2C), which directly represses
CDKN1A; that paper is about a protein this cell does not have, so it
sets no parameter here. None of the three gives an occupancy, affinity
or rate, so the scales are borrowed and the element amount is assumed.

Why a separate element. The CDKN1A promoter slot of l07_noc2l is a
single mutually exclusive footprint that p53 (l07_taf3_reader), TAp63,
FOXO3, FOXO1 and the RUNX3 and FOXO3 SMAD complexes already compete
for. The proximal AP-2 site is p53-independent in PMID 21084835, so
putting the dimer on that shared slot would wrongly make AP-2 and p53
occupancy exclusive. This file therefore declares the proximal AP-2
element separately and sends its completions into the one existing
CDKN1A message, so the gene keeps one transcript, one decay and one
translation with their owner, and p21 protein rises from an input that
needs no p53.

What is left out. The second, upstream association near the p53 site
and the shift in the balance between the two regions over time are not
modelled: the p53-bound states and the completion share they drive
belong to l07_taf3_reader and l07_noc2l, and augmenting that output
would need a second control on a flow that already has one. The right
way in is a cooperative state on the p53-occupied promoter owned by
whoever owns that output. TFAP2C, the repressing family member, and any
AP-2 heterodimer are unknown here, not zero.

What becomes limiting, and who sees it. The free TFAP2A homodimer is
the scarce partner: l07_tfap2a forms it reversibly from free TFAP2A
monomer and spends it on the RB1 contact that occupies the CDH1
promoter, so a dimer held on this element is a dimer unavailable there,
and CDH1 occupancy falls as CDKN1A occupancy rises. Both the monomer
and the dimer keep their one policy each with their owner in
l07_tfap2a, and this element's two states are each drawn by one
component. Downstream, the added completions raise the shared CDKN1A
message, so MessageDecay, the shared free ribosome pool and p21 protein
all respond, alongside the TAp63 and p53 arms.

Conditional, like the other arms here: the element starts supplied at
0.001 U but free TFAP2A starts absent in its owner, so nothing happens
without a TFAP2A input. Compare p21 message and CDH1 promoter occupancy
across a TFAP2A pulse. Illustrative, not a prediction. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_noc2l as p, transcription as tx
from runs.contributions.l07_tfap2a import dimer
from runs.nuclear_inventory import cell, nucleus


class Ap2ProximalSite(p.P21Site):
    source = (
        "PMID 21084835 for the novel proximal AP-2 site in the human "
        "CDKN1A promoter and PMID 8988173 for the direction. One "
        "homodimer per site, counted as two TFAP2A through the dimer "
        "pool of l07_tfap2a. Borrow the open-dependent 1/(U T) binding "
        "and 2 T residence the other CDKN1A contacts use. Occupancy and "
        "the time course of the two regions were not quantified."
    )


class Ap2ProximalOutput(p.P21Output):
    source = (
        "PMID 21084835, direction only, for p53-independent expression. "
        "One mature CDKN1A RNA per allocated completion, into the same "
        "message as the TAp63 and p53 arms."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in (
    "cdkn1a_proximal_ap2_vacant", "cdkn1a_proximal_ap2_tfap2a",
))
# Free TFAP2A and its homodimer keep their policies in l07_tfap2a, and
# the CDKN1A message its decay, translation and controls in l07_noc2l.
# Both states declared here are drawn by one component.
parts: tuple[Component, ...] = (
    Ap2ProximalSite(free=dimer, vacant=vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("l04b_cdkn1a_ap2_binding"),
    Ap2ProximalOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=bound, message=p.message).named("l04b_cdkn1a_ap2_output"),
)
# One element cohort at the scale the other promoters here use.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U}

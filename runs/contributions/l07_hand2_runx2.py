"""R-HSA-9007816. HAND2 holds RUNX2 off DNA, and loses NPPA for it.

Measured. Funato 2009 (PMID 19144722, Development; mouse branchial
arch, with physical interaction and DNA-binding assays) reports that
Hand2 negatively regulates intramembranous ossification of the
mandible by directly inhibiting RUNX2, the master regulator of
osteoblast differentiation. Hand proteins physically interact with
RUNX2 and suppress both its DNA binding and its transcriptional
activity. The interaction is mediated by the N-terminal domain of
the Hand protein and requires neither dimerization with other bHLH
proteins nor DNA binding by Hand, which is why the species that does
this here is free HAND2 rather than a promoter-bound one. Hand2 and
Runx2 partly colocalize in the mandible.

Not measured here: any rate or constant, and the stoichiometry.

What is new, on both sides. l09_runx2_skp2 owns nuclear RUNX2, and
this slot spent today putting three marks on it, GSK3B in
l07_gsk3b_runx2, AKT in l07_akt_runx2_mmp13 and cyclin D1-CDK4 in
l07_cdk4_runx2_p21, besides the partner and promoter routes
l04_runx2_smad1, l05_sp7, l04_runx1_ep300's sibling modules,
l04_bglap_runx2_rb1 and l04_col1a1_runx2_rb1 already had. What none
of them had was an inhibitor that works by holding the factor itself.
On the other side l12_hand2 owns free HAND2, which joins GATA4 on the
NPPA promoter, takes p300 and templates NPPA, from which the cell
builds preproANP and sends it out through SEC61, COPII and the Golgi
to surface corin. Nothing connected the two. Here one free HAND2
takes one nuclear RUNX2 into a reversible complex, and because
suppression of DNA binding is the measured effect, a RUNX2 in that
complex reaches no element at all.

What becomes limiting, and who sees it. Free HAND2, which the NPPA
capture also wants, so sequestering RUNX2 costs the cell NPPA
message, preproANP, its signal cleavage, its Golgi transit and the
proANP that corin cleaves; that pool had only one claimant until this
change, so its one allocation policy was added to its owner with it.
And nuclear RUNX2, which every promoter and partner route above
wants, including the MMP13 and CDKN1A elements added today, plus the
SCF-SKP2 dock and all three kinases, since a held factor is not a
substrate either. So this is the inhibitor that reaches the whole
RUNX2 node at once, rather than one route at a time, and it is paid
for in NPPA.

Borrowed. The l07_esbaf45 1/(U T) capture and 2 T residence, this
cell's standard pairing scale. Funato 2009 reports an interaction and
a loss of DNA binding, not kinetics.

Assumed. One HAND2 per RUNX2. Complete exclusion of the held RUNX2
from DNA and from its kinases, an upper bound on a suppression
measured as reduced binding. HAND1, which the paper shows behaves the
same way, has no stock here and is unknown, not zero. The complex
carries no loss of its own, so it is protected from both partners'
first-order losses over the pulse. Whether a marked RUNX2 can still
be held is not addressed by the evidence and is not represented: only
the unmodified pool is taken, which means the three marks are also
routes of escape from this inhibitor, an inference this file makes
and the paper does not.

Conditional on a context with both: free HAND2 starts where l12_hand2
puts it and nuclear RUNX2 where l09_runx2_skp2 does, so nothing is
held by default. Compare free and held RUNX2, free HAND2, NPPA
message and secreted proANP, and the BGLAP, COL1A1, MMP13 and CDKN1A
occupancies at fixed RUNX2 across free HAND2, which is the
dose-response the branchial arch result implies. Count one RUNX2 and
one HAND2 per complex, both returned on dissociation. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.contributions.l12_hand2 import hand
from runs.nuclear_inventory import cell, nucleus


class HandRunxContact(BAF45Binding):
    source = (
        "R-HSA-9007816, PMID 19144722: Hand proteins physically interact with "
        "RUNX2 and suppress its DNA binding and transcriptional activity, "
        "through the Hand N-terminal domain and without needing bHLH "
        "dimerization or Hand DNA binding. One HAND2 per RUNX2, reversible, "
        "both returned on dissociation. Borrow the l07_esbaf45 1/(U T) "
        "capture and 2 T residence; no constant is reported."
    )


held = cell.stock(nucleus, "hand2_runx2", U)
# Free HAND2 now keeps its one policy in l12_hand2, added there with this
# change, and nuclear RUNX2 keeps its one in l09_runx2_skp2. The one stock
# declared here is spent only by this component's own dissociation, so it
# takes no policy, and it carries no loss: the complex is protected over the
# pulse.
parts: tuple[Component, ...] = (
    HandRunxContact(scaffold=hand, partner=runx2, assembled=held).named("l07b_hand2_runx2_contact"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

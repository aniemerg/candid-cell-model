"""The NOTCH2 ternary also loads the paired HES5 promoter site.

R-HSA-2976726: the NOTCH2 coactivator complex binds the HES5 promoter.
Reactome lists MAML2, MAML3 and MAMLD1 as the mastermind members, with
no stoichiometry, and cites PMID 11866432, the same reference as the
HES1 event resolved in l07_hes1_nicd2.

Measured. Shimizu 2002 (PMID 11866432, Biochem Biophys Res Commun)
tested truncated Notch1, Notch2 and Notch3 intracellular domains on
both a HES1 and a HES5 luciferase reporter, found their activities
markedly different from one another and dependent on which promoter
was used, found relative activities changing with the expression level
of RBP-J kappa, and found the Notch1 and Notch3 activities reduced by
coexpression of the Notch2 domain. The HES5 half of that experiment is
this event; the HES1 half is the other.

Model, and what it reuses. The NOTCH2 domain, its RBPJ and MAML2
partners, its ternary and its eligible sink are all owned by
l07_hes1_nicd2 and are not declared again. The HES5 promoter is the
paired site of l04_hes5_notch, which that file loads with two
NICD1:RBPJ:MAML1 ternaries at once following R-HSA-4396379 and PMID
20972443. The same two-per-promoter stoichiometry is used here for the
NOTCH2 ternary, with the same 1/(U**2 T) loading and 2 T residence, so
the two receptors are compared on one form and differ only in which
ternary fills the site. Output joins the one HES5 message, so its
decay, translation, free-chain loss, pairing into the HES5 dimer pool
and all of their owners stay in l04_hes5_notch, with no second export
or decay owner.

The weight, and why it is not lowered here. At HES1 the NICD1:MAML2
ternary carries a twofold weight, so l07_hes1_nicd2 could express
"active but weaker than what it displaces" by borrowing the existing
weak increment. At HES5 the NICD1 pairing already sits at the plain
l04_mnt completion share, and no weaker non-zero step exists in this
cell's vocabulary, so inventing one would mean inventing a ratio the
source does not give. The NOTCH2-loaded site therefore takes the same
plain share, and the one thing the source does say about HES5, that
the NOTCH2 domain subtracts from the NOTCH1 response, is carried by
competition alone: two NOTCH2 ternaries per loaded promoter are two
that the NICD1 route cannot use, the promoter they hold is one the
NICD1 pairing cannot fill, and the RBPJ and MAML2 inside them are
withdrawn from the NICD1 ternaries of l07_maml2 and l07_maml3 and from
the PTOV1 repressor complexes. The promoter-dependent difference
Shimizu reports between HES1 and HES5 is therefore represented only as
far as the two promoters' existing weights differ, and the rest is
unknown, not zero.

What another component sees. More NOTCH2 domain means more HES5
message, more free HES5 chains and more HES5 dimers, and each dimer
occupies the HES1 promoter of l04_hes5, where one or two bound dimers
cut the HES1 share. So the NOTCH2 domain reaches HES1 twice and in
opposite directions: directly as a weak activator at the HES1 promoter
in l07_hes1_nicd2, and indirectly as a repressor through the HES5
dimers made here. Which prevails is a result of the rates, not
something asserted. Compare a NOTCH2 domain pulse against none at
matched NICD1, MAML2 and RBPJ, and follow HES5 message, chains and
dimers, HES1 occupancy and output, and the ternary partners the NICD1
routes lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_hes5_notch as gene, l07_hes1_nicd2 as n2
from runs.contributions import transcription as tx
from runs.nuclear_inventory import cell, nucleus


class Notch2PairedLoading(gene.PairedLoading):
    source = (
        "PMID 11866432 for occupancy of this promoter by the NOTCH2 "
        "complex, R-HSA-4396379 and PMID 20972443 for two ternaries per "
        "promoter. Keep the l04_hes5_notch loading of 1/(U**2 T) and 2 T "
        "residence unchanged, so only the ternary identity differs."
    )


class Notch2HesFiveTemplate(gene.HesFiveTemplate):
    source = (
        "PMID 11866432 gives no HES5 ratio between the domains. Keep the "
        "plain l04_mnt completion share of the NICD1-loaded site, so the "
        "measured reduction of the NOTCH1 response comes from competition "
        "for the site and its partners rather than from an invented weight."
    )


loaded = cell.stock(nucleus, "hes5_two_nicd2_rbpj_maml2", U)
# The NOTCH2 ternary keeps its one policy in l07_hes1_nicd2, which also
# owns the domain, its loss and its eligible sink. The paired site keeps
# its policy in l04_hes5_notch, added there for this second drawer. The
# HES5 message keeps its decay, translation and downstream there too.
# This loaded state is drawn only by its own unloading.
parts: tuple[Component, ...] = (
    Notch2PairedLoading(ternary=n2.assembled, vacant=gene.vacant,
                        loaded=loaded).named("l07_hes5_nicd2_paired_loading"),
    Notch2HesFiveTemplate(productive=ac.productive, actb=tx.actb_available,
                          aldh2=tx.aldh2_available, available=loaded,
                          message=gene.message).named("l07_hes5_nicd2_template"),
)
# No NOTCH2-loaded HES5 promoter at the start.
start: dict[Stock, Quantity] = {loaded: 0 * U}

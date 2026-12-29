"""A SOX10 dimer with HDAC2 on the POU3F1 promoter supplies Oct6.

R-HSA-9613648: the SOX10 dimer binds the POU3F1 promoter, with HDAC2
and SOX10 listed among the complex members. Its references are PMIDs
21423190, 17699610, 12198163 and 26423937.

Measured, and it settles which state is productive. Jacob 2011 (PMID
21423190, Nat Neurosci) ablated Hdac1 and Hdac2 in mouse Schwann cells
and found massive Schwann cell loss, virtual absence of myelin in
mutant sciatic nerves and greatly reduced Sox10 and Krox20 expression,
and separated the two enzymes: HDAC2 activates the transcriptional
program of myelination in synergy with Sox10, while HDAC1 controls
survival through active beta-catenin. So an HDAC2-containing SOX10
complex here is an activating one, not a repressive one, which is the
opposite of what a deacetylase in a promoter complex would otherwise
suggest and is the reason this file gives that state the higher
weight. The synergy is measured; the size of the increment is not, so
the factor of two is borrowed from l07_foxa2 as elsewhere in this cell
and is the first number to revisit. The result is mouse, and HDAC1 is
not given a role here because the same paper assigns it a different
one.

What this resolves. l04_pou3f1 holds available POU3F1, the Oct6 that
pairs with promoter-bound SOX10 at the EGR2 myelination-specific
element, but it starts at zero with no source and no loss, so that
synergy could only run on a hand-set amount. This file gives Oct6 its
promoter, its message and its turnover, and the event says that
promoter is read by a SOX10 dimer, which makes SOX10 the input to both
halves of the EGR2 step: it occupies the EGR2 element directly and it
makes the partner that completes it.

Model. Two SOX10 of l05_sox10 take one POU3F1 promoter together,
reusing the paired loading of l04_hes5_notch, which was written for two
identical units per promoter and absorbs the identical-reactant
multiplicity in its 1/(U**2 T) rate with the usual 2 T residence; one
free HDAC2 of l07_hdac2 then joins that state with the 1/(U T) capture
and 2 T dwell of the nucleosome readers. The dimer-bound promoter
takes the plain l04_mnt completion share and the HDAC2-containing one
twice that, with processing and export folded into template arrival.
Allocate 0.001 U of the 1 U background locus weight, the figure the
MPZ and EGR2 elements use. Then the standard message decay and ribosome
loading make Oct6, with a 10 T free lifetime borrowed from free SOX10,
the same figure l04_pou3f1 borrows for EGR2.

What another component sees. Each occupied promoter holds two SOX10
away from the MPZ element of l01_mpz, the EGR2 element of l04_pou3f1,
the CDH19 site of l07_cdh19, the GJB1 and MAG elements and the MYRF
route, all of which draw the same pool under its policy there, so this
promoter competes with every other SOX10 target and the dimer
requirement makes that competition quadratic in SOX10 rather than
linear. Each HDAC2-containing state holds one HDAC2 away from the
SUMO1-CREBBP:DAXX complex of l07_hdac2 and from the NuRD core counts.
The message draws the shared ribosome pool. Then the Oct6 it makes
pairs with promoter-bound SOX10 at the EGR2 element, so EGR2 message,
EGR2 protein and the MPZ engagement and SEC61 demand downstream of it
all answer to this promoter. The loop is positive in SOX10 and runs
through two elements.

Conditional on a Schwann-cell context: free SOX10 and free HDAC2 are
both conditional pools in their owners, so nothing is transcribed here
in the generic baseline and the EGR2 comparison of l04_pou3f1 is
unchanged. Compare a SOX10 pulse at low and high free HDAC2, and
follow the two promoter states, the message, available Oct6, the EGR2
element and its message, and the SOX10 the other elements lose.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_pou3f1 as target, transcription as tx, translation as tr
from runs.contributions.l04_hes5_notch import PairedLoading
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_sox10 import free as sox10
from runs.contributions.l07_hdac2 import free as hdac2
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pparg_coactivator import CoactivatedTemplate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Sox10DimerSite(PairedLoading):
    source = (
        "R-HSA-9613648 names a SOX10 dimer at this promoter. Keep the "
        "l04_hes5_notch paired loading, written for two identical units "
        "per promoter: 1/(U**2 T) absorbing the identical-reactant "
        "multiplicity, 2 T residence, both units returned on release. "
        "No affinity for this promoter was found."
    )


class Hdac2Join(NucleosomeContact):
    source = (
        "PMID 21423190: HDAC2 activates the myelination program in "
        "synergy with Sox10. One HDAC2 per dimer-occupied promoter, at "
        "the 1/(U T) capture and 2 T dwell of the other readers here."
    )


class Pou3f1Output(MNTTemplate):
    source = (
        "R-HSA-9613648, direction only. The plain l04_mnt completion "
        "share per dimer-occupied promoter, with processing and export "
        "folded into template arrival, as at the MPZ and EGR2 elements."
    )


class Pou3f1Synergy(CoactivatedTemplate):
    source = (
        "PMID 21423190 reports synergy but no fold change. Borrow the "
        "twofold weight of l07_foxa2 over the plain dimer share for the "
        "HDAC2-containing state. Assumed, and the first number to revisit."
    )


vacant, dimer, with_hdac2 = (cell.stock(nucleus, key, U) for key in (
    "pou3f1_promoter_vacant", "pou3f1_sox10_dimer", "pou3f1_sox10_dimer_hdac2",
))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "pou3f1_mrna", "pou3f1_inactive_mrna", "pou3f1_ribosomes",
))
# Free SOX10 keeps its policy in l05_sox10, free HDAC2 its own in
# l07_hdac2, and available POU3F1 the one added for the loss below in
# l04_pou3f1. The dimer-occupied promoter is drawn by its own unloading
# and by the HDAC2 join, so its policy sits here. The vacant element,
# the HDAC2-containing state and the message are each drawn by one
# component.
parts: tuple[Component, ...] = (
    Sox10DimerSite(ternary=sox10, vacant=vacant, loaded=dimer).named("l07_pou3f1_sox10_loading"),
    Access(pool=dimer).named("l07_pou3f1_sox10_dimer_access"),
    Hdac2Join(reader=hdac2, free=dimer, bound=with_hdac2).named("l07_pou3f1_hdac2_join"),
    Pou3f1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=dimer, message=message).named("l07_pou3f1_sox10_output"),
    Pou3f1Synergy(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=with_hdac2, message=message, gain=2).named("l07_pou3f1_hdac2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_pou3f1_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=target.oct6).named("l07_translate_pou3f1"),
    pt.degradation(target.oct6, 0.1 / T,
                   source="Borrow the free SOX10 lifetime of 10 T, as l04_pou3f1 does for EGR2. "
                          "Enhancer-bound Oct6 is protected."),
)
# 0.001 U of the 1 U background locus weight, as at the MPZ and EGR2
# elements. Promoter vacant, nothing made yet.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (dimer, with_hdac2, message, inactive, engaged)},
}

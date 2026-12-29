"""Give the HOXA2 transcript a source: an EGR2-occupied enhancer, which puts
the same factor that drives the myelin genes here onto a HOX gene.

Reactome R-HSA-5617483 "HOXA2 gene is transcribed" (human release 99,
BlackBoxEvent, in R-HSA-5617472 Activation of anterior HOX genes in
hindbrain development during early embryogenesis), whose annotated
regulators include EGR2, HOXB1, PKNOX1 and the WRAD subunits with KDM6A.

Measured context. PMID 11336508 (Maconochie et al., Dev Biol 2001) is the
direct evidence for this arm: Krox20, the mouse name for EGR2, regulates
Hoxa2 in hindbrain development, and that paper separates how it does so
from its action on Hoxb2. PMID 12027433 (Tümpel et al., Dev Biol 2002)
maps the cis-regulatory network that integrates the inputs controlling
Hoxa2 in hindbrain and cranial neural crest, which is why the element here
is one pooled footprint rather than a single site. The event's own
reference, PMID 20085832 (Yates et al., FEBS Lett 2010), concerns CHD8-
dependent regulation of this gene, a remodeler with no stock in this cell;
that input is unknown here, not zero. None of the three gives an occupancy
or a rate, so the contact and output scales are borrowed.

What this adds. l04_hoxa2 holds the HOXA2 message, its miR-3960 capture
and its translation into nuclear HOXA2, but nothing made the transcript:
the cohort was a supplied pulse. This arm makes it, from the same nuclear
EGR2 pool that l04_hoxb3 declares. Everything downstream stays with its
owner: the message still meets miR-3960 and still translates into the
HOXA2 protein that acts in the hindbrain programme.

Which partner becomes limiting, and what else sees it. Nuclear EGR2, whose
one policy is in l01_mpz. It already drives the MPZ element there, the MAG
element in l04b_mag_egr2, the GJB1 element in l04b_gjb1_sox10 and the NAB2
feedback in l07_egr2_nab2, so a HOXA2 enhancer occupied here is EGR2 not
driving a myelin gene. That is a real trade in this cell and not only
bookkeeping: EGR2 is the shared scarce factor across all four elements,
and the NAB brake acts on it everywhere.

What is left out. HOXB1 and PKNOX1, the two other annotated regulators,
are not read: HOXB1 has a pool in l04_hoxb1 but no measured contact at
this element that this module checked, and PKNOX1 has no stock, so both
are unknown rather than zero and belong to whoever resolves the composite
element. The KDM6A and WRAD regulation listed on the event is the
chromatin arm, which in this cell is a shared K27 and K4 pool rather than
a locus, so it cannot be attached to one gene here. Rhombomere identity,
the thing that actually selects this enhancer in the embryo, has no
representation at all, which is why the element is supplied rather than
standing.

Supply the element and compare hoxa2_message, nuclear HOXA2, the MPZ, MAG
and GJB1 elements and the NAB2 feedback across an EGR2 pulse. Illustrative,
not a prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_hoxa2 import message
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.nuclear_inventory import cell, nucleus


class Hoxa2Element(PromoterBinding):
    source = (
        "PMID 11336508 for Krox20-dependent regulation of Hoxa2 and PMID "
        "12027433 for the composite cis-regulatory region, pooled into one "
        "footprint holding one EGR2. Borrow the open-dependent 1/(U T) "
        "capture and 2 T residence used for the other EGR2 contacts here."
    )


class Hoxa2Output(MNTTemplate):
    source = "PMID 11336508, direction only. One HOXA2 RNA per allocated completion."


vacant, bound = (cell.stock(nucleus, key, U) for key in (
    "hoxa2_enhancer", "hoxa2_enhancer_egr2",
))
# Nuclear EGR2 keeps its one policy in l01_mpz and the HOXA2 message its
# own handling in l04_hoxa2; this arm only adds to that message. Both
# element states here are drawn by one component.
parts: tuple[Component, ...] = (
    Hoxa2Element(free=egr2, vacant=vacant, bound=bound, opened=ac.opened,
                 closed=ac.closed).named("l04b_hoxa2_egr2_binding"),
    Hoxa2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("l04b_hoxa2_egr2_output"),
)
# One element cohort at the scale the other conditional elements here use.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U}

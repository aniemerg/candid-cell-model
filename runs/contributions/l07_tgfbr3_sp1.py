"""An Sp1 site gives the idle betaglycan message its source.

R-HSA-9860130: binding of SP1 to the TGFBR3 gene promoter. Its
references are PMIDs 12399463, 18299279 and 10521429.

What the sources actually support, which is less than the event name.
Lopez-Casillas 2003 (PMID 12399463, J Biol Chem) cloned the mouse
betaglycan promoter and found, by sequence inspection, putative
binding sites for SP1, Smad3, Smad4, muscle regulatory factors such as
MyoD, MEF2 and a retinoic acid receptor, with promoter reporter
activity rising as C2C12 myoblasts converted to myotubes and
betaglycan protein and message rising with them. Ji 1999 (PMID
10521429, J Biol Chem) cloned the 5' region of the rat gene, found no
consensus TATA or CCAAT box, and showed that fragments of it drove high
reporter expression in fetal rat osteoblasts. So the Sp1 site is
predicted from promoter sequence in rodent genes, and what is measured
is promoter activity, not Sp1 occupancy: no chromatin
immunoprecipitation, gel shift, element position, occupancy or fold
change is available. This is weaker evidence than the PPRE of
l07_adipoq_pparg or the RARE of l07_cebpe_rare, and it is labelled as
such rather than dressed up. The element is a hypothesis in the shape
Reactome gives, in a human cell, from rodent promoter sequence.

Not built, and unknown rather than zero. Hempel 2008 (PMID 18299279,
Carcinogenesis) found TGF-beta1 lowering TbetaRIII message in breast
and ovarian cancer lines, so a negative input on this message is
measured; no TGF-beta1-driven transcriptional arm exists in this cell
to carry it, and inventing one would be guesswork. The Smad3, Smad4,
MyoD, MEF2 and retinoic acid sites of the same promoter are likewise
left out, even though this cell has nuclear SMAD2:SMAD4 and all-trans
retinoate, because putative sites in a rodent sequence are not an
assignment. All of them are the obvious ways to deepen this element.

Why it is still worth building. The betaglycan route of l06_tgfbr3 is
complete from message to Golgi arrival, with let-7a capture by the
AGO2:TNRC6C effector, co-translational insertion through a SEC61 site
and COPII export, and the inhibin A competition of l02_inhibin_a reads
its product; but the message itself started at zero with no source at
all, so none of that could run without a hand-set amount. An Sp1 site
is the one input Reactome assigns, so this file gives that message its
source and the loss it then needs.

Model and rates, borrowed. One available Sp1 of l07_lrrfip1 takes the
promoter with the open-dependent 1/(U T) encounter and 2 T residence
that file uses at the PDGFA site, and the occupied promoter takes the
small l04_mnt completion share, with processing and export folded into
template arrival, as it does there. Allocate 0.001 U of the 1 U
background locus weight, the figure the other single promoters use; it
absorbs the unmeasured Pol II share of this gene, and the absence of a
TATA or CCAAT box that Ji reports is not represented in it. The
standard shortening and clearance of l07_translation carry the loss. No
rate here comes from a betaglycan measurement.

What another component sees. Each occupied promoter withdraws one Sp1
from the PDGFA promoter of l07_lrrfip1, where it competes with
LRRFIP1, and from the CDH1 site of l07_sp1, so both fall as TGFBR3
occupancy rises. The new
message then feeds everything downstream of it: let-7a capture, which
l06_elavl1 supplies and which withholds the message from initiation;
a SEC61 translocon site and a committed ribosome from the shared
secretory entry of l06_secretory until the chain reaches the ER lumen;
COPII carriers from the shared capacity of l11_copii; and finally the
Golgi pool that the inhibin A and inhibin B competitions of
l02_inhibin_a and l02_tgfbr3l draw on, where betaglycan presents
inhibin to the activin receptor and takes it away from activin
signalling. So an Sp1 pulse now reaches inhibin presentation through
six steps that were already here and idle.

Conditional on a context that supplies Sp1: available Sp1 is an
optional pulse in l07_lrrfip1 and starts absent, so no betaglycan is
made in the generic baseline and the let-7a comparison that l06_tgfbr3
was built for is unchanged. Compare an Sp1 pulse with none at fixed
let-7a, and follow the message, the held and inserted fractions, Golgi
betaglycan, inhibin competition, and the PDGFA promoter that loses the
factor. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l06_tgfbr3 as route, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_lrrfip1 import sp1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Tgfbr3Site(PromoterBinding):
    source = (
        "PMIDs 12399463 and 10521429: a putative Sp1 site in the rodent "
        "betaglycan promoter, with reporter activity but no measured "
        "occupancy. One Sp1 per promoter. Borrow the open-dependent "
        "1/(U T) encounter and 2 T residence of the PDGFA site in "
        "l07_lrrfip1, so the two Sp1 targets are compared on one form."
    )


class Tgfbr3Output(MNTTemplate):
    source = (
        "PMID 12399463, direction only. The small l04_mnt completion "
        "share per occupied promoter, with rapid processing and export, "
        "as at the PDGFA promoter. The absence of a TATA or CCAAT box "
        "reported by PMID 10521429 is not represented in the weight."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in ("tgfbr3_sp1_vacant", "tgfbr3_sp1"))
inactive = cell.stock(cytosol, "tgfbr3_inactive_mrna", U)
# Available Sp1 keeps its one policy, the available_sp1_access of
# l07_sp1, which already shares it with the CDH1 and PDGFA sites. The betaglycan message keeps its
# declaration and start in l06_tgfbr3, where its policy was added for
# the decay below. The vacant element is drawn by Sp1 capture alone and
# the occupied element by its release alone, so neither needs a policy.
parts: tuple[Component, ...] = (
    Tgfbr3Site(free=sp1, vacant=vacant, bound=bound, opened=ac.opened,
               closed=ac.closed).named("l07_tgfbr3_sp1_binding"),
    Tgfbr3Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=route.message).named("l07_tgfbr3_sp1_output"),
    tr.MessageDecay(message=route.message, inactive=inactive).named("l07_tgfbr3_message_decay"),
)
# 0.001 U of the 1 U background locus weight, as at the other single
# promoters. Element vacant, no shortened cohort yet.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, inactive: 0 * U}

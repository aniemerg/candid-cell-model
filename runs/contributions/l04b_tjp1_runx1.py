"""Give mobile ZO-1 a maker: a RUNX1 element on TJP1, feeding the junctional
links that already exist in this cell.

Reactome R-HSA-8935972 "TJP1 (ZO-1) gene expression is stimulated by RUNX1"
(human release 99, BlackBoxEvent, in R-HSA-8935964 RUNX1 regulates
expression of components of tight junctions).

Measured context. PMID 25452107 (Miao et al., Cell Signal 2015) works in a
human blood-tumour barrier model: miR-18a raises barrier permeability by
lowering RUNX1, and ZO-1, occludin and claudin-5 fall with it, which
places RUNX1 upstream of TJP1 as a positive regulator. The direction is
all that is taken; no occupancy, element position, affinity or rate is
reported, and miR-18a itself has no stock here, so the input to this arm
is whatever already changes free RUNX1.

What the output feeds. l02_tjp1 holds mobile ZO-1 as a fixed 1 U cohort
with no source: it docks at supplied junction sites and links one ACTB
equivalent of filament per link, and l02_tjp1_nhs, l11_cx43_src,
l11_perinexus and l12_dnmbp all build on those junctional forms. This arm
makes that pool instead of assuming it, so RUNX1 availability now sets how
much ZO-1 there is to dock, link filament and carry the Cx43 and DNMBP
contacts. Since the pool now has a maker it also gets its first loss, the
same step l04_gfap_erbb4 took when it gave GFAP a gene; without one a
running gene would fill the pool without bound. The docked and linked
forms keep no loss, as there is no evidence for turnover rates in either
state.

What is shared. Free RUNX1 is the limiting partner and is shared with the
NOTCH4 element of l05_runx1_notch4, which declares it, and with the EP300
and CREBBP pairings of l04_runx1_ep300 and l07_runx1_crebbp; an element
occupied here is RUNX1 unavailable to those. Its one allocation policy is
added with its declaration in l05_runx1_notch4, which it needed already,
and the mobile ZO-1 policy is added with its declaration in l02_tjp1 for
the loss this adds. The message takes the same small l04_mnt Pol II
completion share as the other conditional promoters here and its
ribosomes come from the shared free pool.

Assumed and omitted. One RUNX1 per effective element, with the
open-dependent 1/(U T) capture and 2 T residence borrowed from the other
single-factor contacts in this cell; CBFB, which RUNX1 needs for DNA
binding, is permissive and not read. Occludin and claudin-5, the other two
components that fall with RUNX1 in the same paper, are separate events and
are left to their own authors. The 10 T lifetime of mobile ZO-1 is
borrowed, not measured.

Conditional on an epithelial or endothelial junction context: the element
cohort starts at 0.001 U but free RUNX1 starts empty in its owner, so
nothing runs without a RUNX1 input, and junction sites must still be
supplied in l02_tjp1 for the protein to dock. Compare tjp1_mrna, mobile
ZO-1, docked and actin-linked ZO-1 and the RUNX1:NOTCH4 element across a
RUNX1 pulse. Illustrative, not a prediction. Implemented and parsed only,
not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_tjp1 import mobile
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_runx1_notch4 import factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Tjp1Element(PromoterBinding):
    source = (
        "PMID 25452107 for RUNX1-dependent ZO-1 expression in human "
        "barrier cells. One RUNX1 per effective element, with the "
        "open-dependent 1/(U T) capture and 2 T residence borrowed from "
        "the other single-factor promoter contacts here. CBFB permissive."
    )


class Tjp1Output(MNTTemplate):
    source = "PMID 25452107, direction only. One TJP1 RNA per allocated completion."


vacant, bound = (cell.stock(nucleus, key, U) for key in (
    "tjp1_runx1_element", "tjp1_runx1_element_runx1",
))
message, inactive, busy = (cell.stock(cytosol, "tjp1_" + key, U)
                           for key in ("mrna", "inactive_mrna", "ribosomes"))
# Free RUNX1 gains its one policy with its declaration in l05_runx1_notch4
# and mobile ZO-1 gains its one policy with its declaration in l02_tjp1 for
# the loss added below. Ribosomes keep theirs. The element states here are
# drawn by one component each.
parts: tuple[Component, ...] = (
    Tjp1Element(free=factor, vacant=vacant, bound=bound, opened=ac.opened,
                closed=ac.closed).named("l04b_tjp1_runx1_binding"),
    Tjp1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("l04b_tjp1_runx1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04b_tjp1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=mobile).named("l04b_translate_tjp1"),
    degradation(mobile, 0.1 / T,
                source="Mobile ZO-1 now has a maker, so it gets one loss. No measured "
                       "half-life is available; borrow the 10 T free scaffold lifetime used here."),
)
# One element cohort at the scale the other conditional promoters here use.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U, busy: 0 * U,
}

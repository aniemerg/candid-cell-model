"""R-HSA-8951966, downstream step. Acetylated RUNX3 with p300 induces p14ARF.

The acetylation itself is already in l07_runx3_ep300_ccnd1: p300
binds RUNX3 and marks K94 and K171, and cyclin D1 then displaces
p300. What that module lacked is anything the acetylated form does
that the plain form does not. Add it.

Lee 2013 (PMID 24229708, mouse lung, human adenocarcinoma and cell
lines) reports that Runx3 forms a complex with BRD2 in a
K-Ras-dependent manner early in the cell cycle and that the complex
induces p14ARF and p21, linking K-Ras to the ARF and p53 pathway.
Jin 2004 (PMID 15138260) shows RUNX3 is a p300 acetyltransferase
target and that acetylation protects it from Smurf-mediated loss.
The abstracts give no occupancy, rate or fold, and the first does
not itself name the acetyl marks as the BRD2 contact: that link is
the Reactome reading of the paper.

Model. Only the acetylated RUNX3:p300 complex binds a supplied
CDKN2A ARF promoter element. Plain RUNX3, the p300 pair before
transfer and the cyclin D1 forms do not. The occupied element
gives an induced p14ARF message, translated on shared ribosomes
into the nuclear p14ARF of l09_arf. So ARF now follows RUNX3
acetylation and ends when cyclin D1 strips p300 and HDAC4 resets
the marks. p14ARF then draws charged UBC9 toward SUMO1-MDM2 and
meets its CRL2-KLHDC3 loss, as before.

What limits. RUNX3 is absent by default, so the element is inert
in the standing cell. With RUNX3, p300 and nuclear acetyl-CoA set
how much complex forms, and nuclear cyclin D1 sets how long it
lasts. A complex on the element holds its p300 and cannot be
displaced until it leaves at its 2 T residence, an upper bound on
protection there.

Assumed. BRD2 has no stock and is permissive in the acetylated
complex. One complex per element. The induced message is its own
cohort with standard decay. The supplied p14ARF message of
l04_arf_mir24 is a closed pulse for the miR-24 comparison and is
left alone. miR-24 capture of the induced cohort is unknown, not
zero. p21 induction by the same complex and the K-Ras input are
not assigned.

Compare p14ARF and SUMO1-MDM2 at matched RUNX3 and p300 with
nuclear cyclin D1 off and on. Count one RUNX3 and one p300 per
occupied element. p14ARF keeps one loss and gains this one further
translation. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_runx3_ep300_ccnd1 as acetyl, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_arf import arf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ArfPromoter(PromoterBinding):
    source = (
        "PMID 24229708 by the Reactome reading. One acetylated "
        "RUNX3:p300 complex per element. Borrow the open-dependent "
        "1/(U T) capture and 2 T residence. BRD2 assumed permissive."
    )


class ArfOutput(MNTTemplate):
    source = (
        "PMID 24229708, direction only. Borrow the l04_mnt completion "
        "share per occupied element, with rapid processing and export."
    )


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "cdkn2a_arf_promoter_vacant", "cdkn2a_arf_runx3_k94ac_k171ac_ep300",
))
message, inactive, engaged = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "p14arf_runx3_induced_message", "p14arf_runx3_inactive_message", "p14arf_runx3_engaged",
))
# The acetylated complex is now drawn by cyclin D1 displacement and by
# this promoter, so its policy is added in its owner's file,
# l07_runx3_ep300_ccnd1. Ribosomes have theirs. Every stock declared
# here is drawn by one component.
parts: tuple[Component, ...] = (
    ArfPromoter(free=acetyl.marked, vacant=vacant, bound=bound, opened=ac.opened,
                closed=ac.closed).named("l07b_arf_runx3_binding"),
    ArfOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message).named("l07b_arf_runx3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_arf_runx3_message_decay"),
    # A further translation of the same product from its own message. No effective supply.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=arf).named("l07b_translate_induced_p14arf"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, bound: 0 * U, **{s: 0 * U for s in cytosolic},
}

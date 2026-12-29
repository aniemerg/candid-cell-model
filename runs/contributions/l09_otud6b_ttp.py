"""GP-Q8N6M0-0016579. TTP shortens the life of the OTUD6B message.

PMID 21267069 (Xu et al. 2011, mouse Ba/F3 cells and primary B
lymphocytes, abstract read) is the study behind the annotation. It shows
a catalytically active enzyme, a Cys mutant that loses activity, and
expression induced by cytokine and then dropping fast, with the drop
partly explained by tristetraprolin destabilizing the Otud-6b message
through AU-rich motifs. Enforced OTUD6B arrested cells in G1 and lowered
cyclin D2.

The deubiquitination the annotation names is already in the cell twice,
on named substrates: l09_otud6b takes the K48 chain off LIN28B, and
l09_otud6b_isoforms has the two splice forms act on the eIF4F factors.
The paper adds no third substrate, so none is added here. The cyclin D2
effect it reports is a level, not a reaction, and is left out. What was
missing is the enzyme's own supply: the nuclear pool simply appeared at
an effective rate with nothing upstream.

So the message is resolved. One lumped ARE-bearing OTUD6B message loads
the shared ribosomes of runs.translation and makes the nuclear enzyme,
replacing that effective supply, and ZFP36 binds its ARE and hands it to
DCP1A, EDC3 and DCP2 exactly as it does the FOS message. The decapped
body joins the shared pool l04_dcp2 clears.

This makes OTUD6B supply answer to things it could not reach before.
Free ZFP36 is shared with FOS, so each message slows decay of the other,
and MK2 phosphorylation of ZFP36 in l04_ttp_mk2 pulls TTP into the form
that binds but does not recruit the deadenylase. DCP1A, EDC3 and DCP2
are shared too. Downstream, LIN28B rescue and pri-let-7 processing now
depend on translation and on ribosome supply. The splice isoforms of
l09_otud6b_isoforms keep their own supply: this message stands for the
pool as a whole, and which isoform it makes is not resolved.

The message starts at zero, as does ZFP36, so the default cell is
unchanged and the nuclear enzyme no longer appears from nothing. Supply
the message and compare new OTUD6B, tagged LIN28B and decapped bodies
with ZFP36 present or absent, and with MK2 on. Count each occupied
message as one message and one ZFP36. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import (
    l04_dcp2 as decap, l04_pnrc2 as bridge, l04_ttp_dcp2 as ttpdecap, l04_ttp_mk2 as ttp,
    translation as tr,
)
from runs.contributions.l04_brf1_binding import AREBinding
from runs.contributions.l04_ttp_dcp2 import TtpDecapping
from runs.contributions.l05_cap import CapAccess
from runs.contributions.l09_otud6b import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class Otud6bAre(AREBinding):
    source = (
        "PMID 21267069 for AU-rich motifs in this message and for TTP "
        "acting on it; no affinity is reported. Borrow the FOS values of "
        "l04_brf1_binding unchanged, 2/(U T) association and 0.5/T release. "
        "One ARE-bearing message per TTP, with the number of motifs and "
        "their positions unresolved."
    )


class Otud6bDecapping(TtpDecapping):
    source = (
        "PMID 21267069 gives destabilization, not a route. Reuse the TTP "
        "decapping of l04_ttp_dcp2 as written, including the EDC3 branch "
        "and its twofold faster cap removal, so this message and FOS leave "
        "by the same path. The paper calls TTP a partial explanation, and "
        "what else shortens the message is unknown, not zero."
    )


message, occupied, docked, assisted, inactive, engaged = states = tuple(
    cell.stock(cytosol, key, U) for key in (
        "accessible_otud6b_mrna", "zfp36_otud6b_mrna", "dcp1a_zfp36_otud6b_mrna",
        "edc3_dcp1a_zfp36_otud6b_mrna", "inactive_otud6b_mrna", "otud6b_ribosomes",
    )
)
# ZFP36, DCP1A, DCP2, EDC3 and the ribosomes keep the policies and supplies
# of their own files. The message and the two occupied states are new, and
# the message has three draws: TTP capture, ribosome loading and its own decay.
parts: tuple[Component, ...] = (
    Otud6bAre(cap=message, partner=ttp.free, occupied=occupied).named("l09_otud6b_ttp_capture"),
    CapAccess(cap=message).named("l09_otud6b_message_access"),
    CapAccess(cap=occupied).named("l09_otud6b_ttp_message_access"),
    Otud6bDecapping(substrate=occupied, adaptor=bridge.dcp1a, complexed=docked, edc3=ttpdecap.edc3,
                    assisted=assisted, enzyme=decap.dcp2, body=decap.are_body, cap=decap.cap,
                    released=ttp.free).named("l09_otud6b_message_decapping"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_otud6b_message_decay"),
    # 293 aa, about 33 kDa (UniProt Q8N6M0), on the 35.9 kDa at 1/T mass
    # convention of l04_cebpa. Nuclear entry after translation is assumed
    # rapid, as in l07_egr1_trib1.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=active,
                   turnover=(35.9 / 33) / T).named("l09_otud6b_translation"),
    synthesis(message, 0 * U / T,
              source="Optional cytokine-induced message. The paper's induction is a stimulus, not a rate."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

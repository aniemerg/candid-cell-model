"""Make RUNX2 from an estrogen response element on its distal promoter, so
the osteoblast programme in this cell has a source instead of a pulse.

Reactome R-HSA-8939904 "Activated ESR1 binds the RUNX2 gene promoter"
(human release 99, in R-HSA-8939902 Regulation of RUNX2 expression and
activity).

Measured context, and the isoform it fixes. PMID 23403054 (Kammerer et
al., Mol Cell Endocrinol 2013) reports that estrogen receptor alpha and
estrogen-related receptor alpha are both transcriptional regulators of
the Runx2-I isoform. RUNX2 is transcribed from two promoters, and
Runx2-I is the distal-promoter product, so "the RUNX2 gene promoter" in
the event title is that promoter and not the proximal one; the element
here is named for it. The paper gives no occupancy, affinity or rate, so
the contact scales are borrowed from the other single-factor promoter
contacts in this cell. The ERRalpha arm of the same paper is a separate
factor with its own nuclear pool in l03_esrra and belongs to a separate
author; it is unknown here, not zero.

What the output feeds. RUNX2 reaches almost everything osteoblastic in
this cell and had no maker: l09_wwp1 holds the cytosolic eligible pool
that l09_runx2_skp2 imports to the nuclear pool, and from there RUNX2
drives BGLAP and COL1A1 with RB1 (l04_bglap_runx2_rb1,
l04_col1a1_runx2_rb1), pairs with SMAD1 (l04_runx2_smad1), SP7
(l05_sp7), HEY1 (l04_runx2_hey1) and HDAC6 (l04_runx2_hdac6), is held by
YAP1 at BGLAP (l04_bglap_yap1) and is cleared through SKP2 and the
nuclear proteasome. All of that ran off a supplied pulse. This arm makes
the chain instead: an occupied element templates the Runx2-I message,
which is translated into the cytosolic eligible pool, imported and used.
Because the protein already has the WWP1 and SKP2 routes as its loss, no
new loss is added and nothing here changes the existing turnover.

What is shared, and what it costs elsewhere. Active ESR1 dimers are the
limiting partner: the same nuclear pool runs the TFF1 cycle of l04_esr1,
the ATAD2 and BCAS3 contacts and the HSP90 chaperone cycle of
l02_esr1_chaperone, so an element occupied here is a dimer unavailable
there and TFF1 output falls as RUNX2 output rises. That pool needed an
allocation policy for the draws it already had; it is added with its
declaration in l04_esr1. The message takes the same small l04_mnt Pol II
completion share as the other conditional promoters and its ribosomes
come from the shared free pool.

Assumed and omitted. One ESR1 dimer per effective element, counted
through the dimer pool, with the open-dependent 1/(U T) capture and 2 T
residence borrowed; coactivator recruitment, which l04_esr1 resolves at
TFF1 as a separate p300 step, is folded into the occupied state here
rather than repeated. The two RUNX2 isoforms are not separated in the
protein pool, so the message made here is labelled for the isoform while
the product joins the one eligible RUNX2 cohort. Estrogen itself is not
read: the input is whatever already makes active ESR1 dimers, which start
at zero in the generic cell, so this arm is silent until a run supplies
them.

Supply the element and compare runx2_i_mrna, eligible and nuclear RUNX2,
BGLAP and COL1A1 output and tff1_induced_rna across an ESR1 pulse.
Illustrative, not a prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_wwp1 import client
from runs.expression_inventory import cytosol
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Runx2DistalElement(PromoterBinding):
    source = (
        "PMID 23403054 for ESR1 regulation of the Runx2-I isoform, which "
        "is the distal-promoter product. One ESR1 dimer per effective "
        "element, with the open-dependent 1/(U T) capture and 2 T "
        "residence borrowed from the other single-factor contacts here. "
        "Coactivator recruitment is folded into the occupied state."
    )


class Runx2DistalOutput(MNTTemplate):
    source = "PMID 23403054, direction only. One Runx2-I RNA per allocated completion."


vacant, bound = (cell.stock(nucleus, key, U) for key in (
    "runx2_distal_promoter", "runx2_distal_promoter_esr1",
))
message, inactive, busy = (cell.stock(cytosol, "runx2_i_" + key, U)
                           for key in ("mrna", "inactive_mrna", "ribosomes"))
# Active ESR1 dimers gain their one policy with their declaration in
# l04_esr1. The eligible RUNX2 pool is only added to here, never drawn,
# and keeps its own handling in l09_wwp1 and l09_runx2_skp2. Ribosomes
# keep their policy. Both element states have one draw each.
parts: tuple[Component, ...] = (
    Runx2DistalElement(free=esr1, vacant=vacant, bound=bound, opened=ac.opened,
                       closed=ac.closed).named("l04b_runx2_esr1_binding"),
    # This element and the homeodomain element of l04_runx2_dlx5 both
    # draw the vacant distal promoter, so its one policy sits here with
    # the owner.
    RemodelerAccess(pool=vacant).named("l04b_runx2_distal_promoter_access"),
    Runx2DistalOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=bound, message=message).named("l04b_runx2_esr1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04b_runx2_i_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=client).named("l04b_translate_runx2_i"),
)
# One element cohort at the scale the other conditional promoters here use.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U, busy: 0 * U,
}

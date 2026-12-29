"""R-HSA-8939963. Akt marks the RUNX2 runt domain for MMP13.

Measured. Pande 2013 (PMID 23389849, J Cell Physiol; purified
recombinant protein in vitro and metastatic breast cancer cells in
vivo) shows Akt phosphorylates Runx2 at three critical residues
within the runt DNA-binding domain, that this stimulates DNA binding
of the purified protein, and that it enhances the in vivo genomic
interaction with a target gene promoter, MMP13. Mutating the three
sites reduces Runx2 DNA-binding activity, and pharmacological
inhibition of PI3K/Akt in those cells lowers Runx2 DNA binding
together with the expression of metastasis-related Runx2 target
genes. The paper is explicit that Akt signalling does not appear to
interfere with the CBFbeta-Runx2 interaction.

Not measured here: any rate, the order of the three events, how much
stronger the marked protein binds, and which Akt isoform does it.

What is new, and why the sign comes out right. The cell already has
nuclear RUNX2 (l09_runx2_skp2 declares it, with the SCF-SKP2 route,
and l07_gsk3b_runx2 adds the GSK3B inhibitory mark), its EP300,
CREBBP, SMAD1, SP7 and HEY1 partners, and its BGLAP and COL1A1
promoters, plus active AKT2 in l11_c2cd5, which l07_gata2 uses on
GATA2. It had no RUNX2 route whose rate could rise. A mark that only
moved RUNX2 into a separate pool would read as inhibition, the wrong
sign for this measurement, so this file adds the element the paper
measured instead: an MMP13 promoter cohort that both forms of RUNX2
can occupy, the marked form at a higher association. One AKT2 spends
three ATP for three ADP to put three phosphates on one nuclear
RUNX2, keeping the kinase, and the marked protein then competes for
MMP13 sites more effectively than the unmodified protein does. The
measured loss on mutation is a reduction, not an abolition, so both
forms bind.

What changes, and who sees it. MMP13 message rises with the marked
cohort, which is the measured output. At the same time the marked
form is a separate pool, so the unmodified routes see less RUNX2:
the EP300 and CREBBP pairs, the SMAD1, SP7 and HEY1 partners, the
BGLAP and COL1A1 promoters, the SCF-SKP2 dock and the GSK3B mark all
draw the same unmodified pool. Because Akt does not disturb the
CBFbeta interaction, that diversion is a property of how this cell
keeps one pool per modification state, not a claim that marked RUNX2
is unfit for those targets; connecting the marked form to them is
the obvious next step and would need edits in their own files. The
transfer debits the shared adenylate pool three times per event, and
the element draws on the shared Pol II completion share.

Borrowed. The l06_cdh1_ck2 transfer, 1/(U T) at unit kinase with a
1 U ATP half response, as l07_gata2 borrows it for AKT2 on GATA2,
with the shared l10_exchange adenylate pool. The l04_nkx28
open-dependent 1/(U T) capture and 2 T residence for the unmodified
form at the element, and the l04_mnt completion share and message
decay. The 0.001 U synthetic locus weight of l04_nkx28. The 10 T
free-factor lifetime for the marked form.

Assumed. Three phosphates in one event, since the paper names three
residues but no order; this is the same choice l06_cdh1_ck2 flags
when it counts modifications without specifying order, except that it
resolves them in stages and this does not. The marked form
associates three times as strongly: the direction is measured, the
ratio is not, and it is the first thing to replace. AKT2 stands for
Akt, with no isoform specificity, as elsewhere in this cell. No
phosphatase is assigned, so the marked form carries a first-order
loss instead of returning to the unmodified pool, which also means
its clearance by SCF-SKP2 is not resolved. MMP13 translation,
secretion, activation and collagen cleavage are not represented, so
this stops at the message; the other metastasis-related targets the
paper measures have no elements here and are unknown, not zero. The
breast cancer context is not imposed on the cell.

Conditional on an Akt-active nucleus: active AKT2, nuclear RUNX2 and
ATP all start where their own modules put them, so nothing is marked
by default and the element stays empty. Compare marked RUNX2, MMP13
message, the EP300 and CREBBP pairs and BGLAP output at fixed RUNX2
with high and low active AKT2, which is this cell's version of the
PI3K/Akt inhibition the paper ran, and again with the marked
association set equal to the unmodified one, which isolates the
affinity change from the diversion. Count one RUNX2 and three
phosphates in each marked unit, three ADP per transfer, and one
RUNX2 and one element per occupied state. The kinase is retained.
Implemented and parsed only, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount,
)
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_cdh1_ck2 import atp_c, adp_c
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class RuntDomainMark(Component):
    source = (
        "R-HSA-8939963, PMID 23389849: Akt phosphorylates Runx2 at three "
        "critical residues within the runt DNA-binding domain and stimulates "
        "its DNA binding. Three phosphates in one event, order not resolved. "
        "Borrow the l06_cdh1_ck2 transfer, 1/(U T) at unit kinase with a 1 U "
        "ATP half response, as l07_gata2 does for AKT2 on GATA2. The kinase "
        "is retained and no rate is reported for this pair."
    )
    kinase: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * kinase * before * atp / (1 * U + atp),
        per_cycle=[move(1, before, after), move(3, atp, adp)],
        publish_extent=True,
    )


class Mmp13Site(PromoterBinding):
    source = (
        "PMID 23389849: both forms bind, since mutating the three sites "
        "reduces rather than abolishes DNA binding, and the marked form "
        "shows enhanced genomic interaction at the MMP13 promoter. The "
        "unmodified form takes the l04_nkx28 open-dependent 1/(U T) capture "
        "and 2 T residence; the marked instance raises association threefold, "
        "a direction that is measured and a ratio that is not."
    )


class Mmp13Output(MNTTemplate):
    source = (
        "PMID 23389849, direction only. Borrow the l04_mnt completion share "
        "per occupied element, the same weight whichever form occupies it, "
        "since the measured change is in occupancy and not in output per site."
    )


marked, vacant, by_plain, by_marked = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "runx2_akt_runt_3p", "mmp13_vacant", "mmp13_runx2", "mmp13_runx2_akt_3p",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "mmp13_message", "mmp13_inactive_message",
))
# Nuclear RUNX2 keeps its one policy in l09_runx2_skp2, active AKT2 is read
# and retained, and the adenylate pool keeps its own with l10_exchange. Of
# the stocks declared here the marked form has two spenders, element binding
# and loss, and the vacant cohort has two, the two binding components; each
# takes one policy. The two occupied states have one spender each.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=marked).named("l07b_runx2_akt_marked_access"),
    RemodelerAccess(pool=vacant).named("l07b_mmp13_vacant_access"),
    RuntDomainMark(kinase=akt2, before=runx2, after=marked,
                   atp=atp_c, adp=adp_c).named("l07b_runx2_akt_mark"),
    Mmp13Site(free=runx2, vacant=vacant, bound=by_plain, opened=ac.opened,
              closed=ac.closed).named("l07b_mmp13_runx2_binding"),
    Mmp13Site(free=marked, vacant=vacant, bound=by_marked, opened=ac.opened,
              closed=ac.closed, association=3 / (U * T)).named("l07b_mmp13_marked_binding"),
    *(Mmp13Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=state, message=message).named(f"l07b_mmp13_output_{label}")
      for state, label in ((by_plain, "plain"), (by_marked, "marked"))),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_mmp13_message_decay"),
    degradation(marked, 0.1 / T,
                source="Borrow the 10 T free-factor lifetime; no phosphatase is assigned."),
)
# One synthetic locus weight; the kinase and the factor are what is conditional.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (marked, by_plain, by_marked, *cytosolic)},
}

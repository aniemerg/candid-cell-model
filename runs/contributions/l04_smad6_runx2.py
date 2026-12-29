"""RUNX2 brings SMAD1 to the OSE2-a site of the SMAD6 promoter.

Reactome R-HSA-8878013 (release 99, nucleoplasm): RUNX2 and the
SMAD1 complex bind the SMAD6 gene promoter. Wang et al. 2007 (J Biol
Chem 282:10742, PMID 17215250), osteoblasts with reporters, gel
shift and ChIP: Runx2 or BMP-2 stimulated the -2006/+45 and
-1191/+45 Smad6 reporters, mutation of the OSE2-a site (-1036/-1031)
abolished both effects, Runx2 binds OSE2-a, and Smad1 reaches that
site through Runx2. Smurf1 also binds there through Runx2 and
inhibits, and Smad1 excludes it. No occupancy, fold change or rate
is taken from the abstract.

Already present. l12_smad6 has the BMP-responsive SMAD6 promoter
(0.001 U), bound only by the SMAD1:SMAD4:CBP complex, with the one
message, its translation and the loss of free SMAD6, which acts on
active ALK2 in l09_ube2o. Nuclear RUNX2 is the pool of
l09_runx2_skp2. The SMAD1:SMAD4 trimer is the pool of l07_smad.

Model. RUNX2 binds the vacant promoter at the open-chromatin scale.
The SMAD1:SMAD4 trimer then joins the RUNX2-occupied promoter and
never the bare site here, which is the measured dependence on
Runx2. Both occupied states write the existing SMAD6 message: full
MNT weight with the trimer, half with RUNX2 alone.

What changes. With BMP input, RUNX2 opens a second route to SMAD6
message beside the CBP-loaded complex, so SMAD6 protein and ALK2
inhibition rise with nuclear RUNX2. RUNX2 held here is withdrawn
from SP7 pairing, the HEY1 hold and SKP2 tagging, and the trimer
from ID1 sites, CBP loading and its phosphatases. The two routes
share one vacant promoter pool, so RUNX2 occupancy also competes
with the CBP complex. Sum vacant and the three occupied states for
promoters.

Assumed. One RUNX2 and one trimer per promoter equivalent, 1/(U T)
contacts and 2 T residences. The half weight for RUNX2 alone
reflects reporter stimulation by Runx2 without added BMP, a
direction, not a measured ratio. Nuclear SMURF1 has no stock, so its
inhibitory occupancy and its exclusion by SMAD1 are unknown here,
not zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l12_smad6 as gene, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad import heterotrimer
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus


class Ose2Binding(PromoterBinding):
    source = (
        "R-HSA-8878013; PMID 17215250: Runx2 binds the OSE2-a element "
        "(gel shift, ChIP). Borrow the open-dependent 1/(U T) encounter "
        "and 2 T residence of l04_nkx28. No measured affinity."
    )


class SmadTether(NucleosomeContact):
    source = (
        "PMID 17215250: Smad1 reaches OSE2-a through Runx2 (ChIP). One "
        "SMAD1:SMAD4 trimer per RUNX2-occupied promoter. Assume 1/(U T) "
        "contact and 2 T residence. RUNX2 stays while the trimer is bound."
    )


class Ose2Output(Component):
    source = (
        "PMID 17215250, direction only: Runx2 and BMP-2 each stimulate "
        "the promoter through OSE2-a. Trimer-bound promoters take the "
        "l04_mnt Pol II share, RUNX2 alone half of it. Ratio assumed."
    )
    alone: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    partial = parameter(0.5, within=(0, 1))
    transcript = flow(source=external("implicit_nucleotides"), target=message,
                      rate=ac.elongation.turnover * pol * (tethered + partial * alone)
                      / (1 * U + actb + aldh2), publish_total=True)


alone, tethered = states = tuple(cell.stock(nucleus, key, U) for key in (
    "smad6_promoter_runx2", "smad6_promoter_runx2_smad1_smad4",
))
parts: tuple[Component, ...] = (
    Ose2Binding(free=runx2, vacant=gene.vacant, bound=alone, opened=ac.opened,
                closed=ac.closed).named("l04_smad6_ose2_runx2_binding"),
    SmadTether(reader=heterotrimer, free=alone, bound=tethered).named("l04_smad6_ose2_smad1_tether"),
    Ose2Output(alone=alone, tethered=tethered, pol=ac.productive, actb=tx.actb_available,
               aldh2=tx.aldh2_available, message=gene.message).named("l04_smad6_ose2_output"),
    # RUNX2 release and trimer capture both draw the RUNX2-occupied
    # promoter, owned here. RUNX2, the trimer and the vacant promoter
    # keep their policies in l09_runx2_skp2, l07_smad and l12_smad6.
    RemodelerAccess(pool=alone).named("l04_smad6_ose2_runx2_access"),
    # Trimer release here and whole-pair departure (l04_runx2_smad1) both draw the tethered state.
    RemodelerAccess(pool=tethered).named("l04_smad6_ose2_tethered_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

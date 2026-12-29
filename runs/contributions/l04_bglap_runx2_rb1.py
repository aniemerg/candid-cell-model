"""RUNX2 and RB1 on the BGLAP promoter supply pro-osteocalcin.

Reactome R-HSA-8985485 (release 99, nucleoplasm): RUNX2 and RB1
bind the BGLAP gene promoter. Thomas et al. 2001 (Mol Cell 8:303,
PMID 11545733): pRb binds CBFA1 (RUNX2), associates with
osteoblast-specific promoters in vivo in a CBFA1-dependent manner,
and the two synergistically activate an osteoblast-specific
reporter. Calo et al. 2010 (Nature 466:1110, PMID 20686481), mouse:
Rb status directs mesenchymal precursors toward bone. Abstracts
only. No fold, occupancy or rate is taken.

Already present. Nuclear RUNX2 is an osteoblast-like pulse drawn by
SCF-SKP2, SP7 and HEY1 (l09_runx2_skp2). Available RB1 masks E2F3
promoters and is removed by CDK phosphorylation (l07_e2f).
Gamma-carboxylated pro-osteocalcin in the ER leaves by COPII, is
cut by FURIN and binds collagen I, SPP1 and apatite (l11_bglap,
l02_bglap, l02_phex), but arrived only as a supplied pulse. GGCX
with reduced vitamin K carboxylates F7 and MGP (l11_f7_export).

Model, for an optional osteoblast context. The BGLAP promoter is
0.001 U, the weight of other single promoters, and is inert without
RUNX2. One RUNX2 binds an accessible promoter. One RB1 joins the
RUNX2-bound promoter, as its promoter contact needs RUNX2. The
RUNX2 state templates at the basal weight and the RUNX2:RB1 state
at twice that. The message is translated at SEC61 into ER
pro-osteocalcin, which GGCX carboxylates at three glutamates
before it joins the existing export pool.

What changes. Osteocalcin secretion now follows RUNX2 and
unphosphorylated RB1, so CDK activity that removes RB1, and RB1
held on E2F3 promoters, lower it. Each chain uses three reduced
vitamin K, three CO2 and three O2, in competition with F7 and MGP
for GGCX and vitamin K. Count the promoter once across its three
states and one RUNX2 and one RB1 per occupied state.

Assumed. The twofold coactivated weight is illustrative. Three Gla
sites per chain is the human count at positions 17, 21 and 24.
Only fully carboxylated chains leave the ER. Undercarboxylated
secretion is not represented. Signal removal and folding are
inside SEC61 transit. RUNX2 defaults to zero, so the route is
silent until it is supplied. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, transcription as tx, translation as tr
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l07_e2f import rb1
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_bglap import er as carboxylated
from runs.contributions.l11_f7_export import epoxide, ggcx, reduced
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RunxSite(PromoterBinding):
    source = (
        "R-HSA-8985485, PMID 11545733. One RUNX2 per promoter. Borrow "
        "open chromatin gating, 1/(U T) capture and 2 T residence."
    )


class CoactivatorJoining(BAF45Binding):
    source = (
        "PMID 11545733: pRb reaches the promoter through RUNX2. One RB1 "
        "per RUNX2-bound promoter. Assume 1/(U T) contact and 2 T stay."
    )


class RunxOutput(MNTTemplate):
    source = "Assume the l04_mnt Pol II share for a RUNX2-bound promoter, with rapid export."


class CoactivatedOutput(OccupiedCadherin):
    source = (
        "PMID 11545733, direction only: pRb and RUNX2 activate together. "
        "Assume twice the basal weight for the RUNX2:RB1 promoter."
    )


class OsteocalcinEntry(entry.LuminalTransit):
    source = (
        "Borrow unit SEC61 capture and 1 T transit from l06_secretory. "
        "Signal removal and folding are implicit."
    )


class OsteocalcinCarboxylation(Component):
    source = (
        "GGCX with reduced vitamin K, CO2 and O2. Borrow the l02_mgp "
        "form: unit midpoints and one site per T when saturated, here "
        "three sites per completed chain, so 1/3 chain per T. GGCX is "
        "retained. Water is buffered."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    turnover = parameter(1 / (3 * T), nonnegative=True)
    finish = cycle(
        rate=turnover * enzyme * chain / (1 * U + chain) * donor / (1 * U + donor)
        * oxidant / (1 * U + oxidant) * carbon / (1 * U + carbon),
        per_cycle=[move(1, chain, ready), move(3, donor, spent), spend(3, carbon), spend(3, oxidant)],
        publish_extent=True,
    )


vacant, bound, paired = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "bglap_promoter_vacant", "bglap_promoter_runx2", "bglap_promoter_runx2_rb1",
))
message, inactive, busy, chain = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "bglap_message", "bglap_inactive_message", "bglap_sec61", "er_pro_bglap_uncarboxylated",
))
parts: tuple[Component, ...] = (
    RunxSite(free=runx2, vacant=vacant, bound=bound, opened=ac.opened,
             closed=ac.closed).named("l04_bglap_runx2_binding"),
    CoactivatorJoining(scaffold=bound, partner=rb1, assembled=paired).named("l04_bglap_runx2_rb1_joining"),
    # RUNX2 release and RB1 joining both draw the RUNX2-bound promoter.
    # RUNX2, RB1, SEC61 sites, ribosomes, GGCX resources and the ER
    # export pool keep their owners' policies.
    RemodelerAccess(pool=bound).named("l04_bglap_runx2_bound_access"),
    # RUNX2 alone and the soluble RUNX2:RB1 pair (l04_runx2_rb1) both
    # draw the vacant promoter. RB1 release and pair release both draw
    # the paired state.
    RemodelerAccess(pool=vacant).named("l04_bglap_promoter_vacant_access"),
    RemodelerAccess(pool=paired).named("l04_bglap_runx2_rb1_access"),
    RunxOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("l04_bglap_runx2_output"),
    CoactivatedOutput(bound=paired, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                      actb=tx.actb_available, aldh2=tx.aldh2_available,
                      rna=message).named("l04_bglap_runx2_rb1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_bglap_message_decay"),
    OsteocalcinEntry(template=message, channel=entry.site, ribosome=entry.free, complex_=busy,
                     lumen=chain).named("l04_bglap_sec61_entry"),
    OsteocalcinCarboxylation(enzyme=ggcx, chain=chain, ready=carboxylated, donor=reduced,
                             spent=epoxide, carbon=gas, oxidant=oxygen).named("l04_bglap_carboxylation"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear_states, *cytosolic_states)}
start[vacant] = 0.001 * U

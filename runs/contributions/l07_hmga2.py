"""P52926. PMC2662269 reports HMGA2 and activated SMAD3/4
cooperation at the proximal Snail1 promoter. Transfer the direction
to a permissive epithelial context. Resolve only cooperative output.
Assume HMGA2 binds first and holds one SMAD3-SMAD4 trimer before
release. Share the existing effective SNAI1 site with WT1 without
implying overlapping motifs. Leave epicardial WT1 action disabled
for the epithelial comparison.

Vary HMGA2 at fixed TGFBR1. Compare SMAD3 remaining for SMAD7
and SERPINE1 with SNAI1 delivery to CDH1. Include both occupied
states in HMGA2 and promoter totals. Count two SMAD3, one SMAD4
and four phosphate equivalents per recruited trimer. Protection
from PPM1A lasts until release. No new message or protein pools.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad7_pai import trimer
from runs.contributions.l07_wt1 import Snai1Output, site, message
from runs.nuclear_inventory import cell, nucleus


class HmgaFootprint(PromoterBinding):
    source = "Borrow SNAI1 accessible 1/(U T) association and 2 T residence."


class SmadCooperation(NucleosomeContact):
    source = "Match 1/(U T) association and 2 T dwell for capture after HMGA2. Closed HMGA2 pulse."


factor, bound, induced = (
    cell.stock(nucleus, key, U) for key in ("free_hmga2", "snai1_hmga2", "snai1_hmga2_smad3_smad4")
)
parts: tuple[Component, ...] = (
    HmgaFootprint(free=factor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=site).named("snai1_promoter_access"),
    RemodelerAccess(pool=bound).named("snai1_hmga2_access"),
    SmadCooperation(reader=trimer, free=bound, bound=induced),
    Snai1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=induced, message=message).named("snai1_from_hmga2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, bound, induced)}

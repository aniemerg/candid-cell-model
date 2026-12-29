"""PMID 11744733. Human CITED4 association with CBP/p300
and TFAP2 coactivation motivate a CBP-bound cohort. Transfer
to a permissive epithelial CDH1 context. Assume coactivation
by stabilizing the existing RB1:AP-2alpha footprint at unchanged
productive weight. Release the CBP pair before site clearance or
KCTD15 masking. No inference of target-specific acetyl transfer.

Vary CITED4 at fixed AP-2alpha and limiting CBP. Compare KCTD15
masking, CDH1 RNA entering export and CBP available to SMAD1.
One CBP and one CITED4 per pair or retained footprint. Count
one RB1 and two TFAP2A per retained site. Promoter weight fixed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.acetylation import crebbp
from runs.contributions import l07_tfap2a as ap, transcription as tx
from runs.contributions.l07_ctbp import CtBPContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CitedContact(CtBPContact):
    source = "Assume SMAD-like CBP kinetics, 1/(U T) capture and 2 T dwell at each contact."


class RetainedAp2(ap.AP2Output):
    source = "Keep existing occupied weight at twice basal as in l07_tfap2a."


free, pair, held = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_cited4", "cited4_cbp", "cdh1_rb1_tfap2a_cited4_cbp",
))
parts: tuple[Component, ...] = (
    CitedContact(reader=crebbp, free=free, bound=pair).named("cited4_cbp_pair"),
    Access(pool=pair).named("cited4_cbp_access"),
    # The footprint uses the allocation in l04_kctd15.
    CitedContact(reader=pair, free=ap.bound, bound=held).named("cited4_cdh1"),
    RetainedAp2(bound=held, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                actb=tx.actb_available, aldh2=tx.aldh2_available, rna=ap.cdh.rna),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""Q15573. Partition TBP between TAF1A-dependent SL1, TFIID and TFIIIB.

PMIDs 7801123 and 11250903, human SL1 reconstitution and Pol I
recruitment. Use one TAF1A, TBP and complementary TAF1B/C/D set per
SL1. Represent TAF1A with the other TAFs first, then rapid TBP import
and capture. This order is assumed. Include the existing two TAF1B
acetyl marks in the supplied complement. Require UBTF activation
before these particular templates contribute to 47S transcription.

Reassign part of l05_ubtf.pending to UBTF-bearing sites without SL1.
At matched cyclin D1-CDK4 compare limiting TAF1A and shared TBP inputs
for 47S production versus TAF11/13 incorporation. TBP remains on the
loaded promoter through initiation. Count each TAF in the intermediate,
soluble complex and all downstream SL1 states, with no fresh site made.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_taf11_13 import tbp
from runs.contributions.l05_ubtf import pending
from runs.contributions.l07_bdp1 import TfiiibLoading
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Sl1Contact(BAF45Binding):
    source = "Assume reversible 1/(U T) capture and 2 T residence matching shared TFIID assembly."


class Sl1Commitment(TfiiibLoading):
    source = "Assume commitment on the BDP1 1/(U T) scale and stable promoter retention during this G1 pulse."


factor, rest, tafs, assembled, site = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_taf1a", "sl1_taf1b_ac2_c_d", "sl1_tafs", "soluble_tbp_sl1_tafs", "ubtf_before_sl1",
))
parts: tuple[Component, ...] = (
    Sl1Contact(scaffold=rest, partner=factor, assembled=tafs).named("sl1_taf1a"),
    Sl1Contact(scaffold=tafs, partner=tbp, assembled=assembled).named("sl1_tbp"),
    Sl1Commitment(partial=site, factor=assembled, ready=pending),
    RemodelerAccess(pool=tafs).named("sl1_tafs_access"),
    RemodelerAccess(pool=assembled).named("sl1_soluble_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

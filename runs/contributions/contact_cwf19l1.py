"""Reversible occupancy of free CWF19L2 by either terminal form of human CWF19L1."""
from cellmodel import T, U
from runs.contributions.bl_nta_cwf19l1 import client
from runs.contributions.l04_ils import cwf19 as peer
from runs.contributions.l09_turnover import Access
from runs.expression_sources import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.partner_binding import Contact


# Human UniProtKB 2026_04 CWF19L1 Q69YN2 and CWF19L2 Q2TBE0. PMID 32296183. HuRI reports this
# human binary pair. Both proteins have annotations for spliceosomal RNA processing. Consider
# a soluble encounter with CWF19L2 before it associates with an intron lariat spliceosome. The
# interaction alone cannot assign a catalytic step to the pair.
# A paired CWF19L2 cannot enter the clamp on the major intron lariat spliceosome. Existing
# remodeling releases its own CWF19L2. No extra lariat cut is assigned.
# The isolated pair and mutual exclusion are hypotheses. Keep the two terminal forms
# kinetically identical. Each occupied U retains one U of each participant and protects both
# from free-chain loss. Release returns their original identities.
# Borrow the encounter and release scales of partner_binding.Contact in 1/(U T) and 1/T. Their
# assumed ratio of release to association is 4 U. No affinity was measured here.
# Assume reversible nuclear exchange of each free chain on the translation completion scale of
# 1/T. The import and return coefficients are illustrative. Carriers and energy are implicit.
# Only the returned cytosolic chain is again subject to its original free-chain loss.

start = {}
plain_nuclear = cell.stock(nucleus, "contact_cwf19l1_plain_nuclear", U)
start[plain_nuclear] = 0 * U
plain_held = cell.stock(nucleus, "contact_cwf19l1_plain_held", U)
start[plain_held] = 0 * U
acetyl_nuclear = cell.stock(nucleus, "contact_cwf19l1_acetyl_nuclear", U)
start[acetyl_nuclear] = 0 * U
acetyl_held = cell.stock(nucleus, "contact_cwf19l1_acetyl_held", U)
start[acetyl_held] = 0 * U

parts = (
    Access(pool=peer).named("contact_cwf19l1_peer_access"),
    Access(pool=client.plain).named("contact_cwf19l1_plain_access"),
    Delivery(incoming=client.plain, ready=plain_nuclear, speed=0.5 / T).named(
        "contact_cwf19l1_plain_entry"
    ),
    Delivery(incoming=plain_nuclear, ready=client.plain, speed=0.5 / T).named(
        "contact_cwf19l1_plain_return"
    ),
    Access(pool=plain_nuclear).named("contact_cwf19l1_plain_nuclear_access"),
    Contact(
        incoming=plain_nuclear, existing=peer, occupied=plain_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_cwf19l1_plain_pair"),
    Access(pool=client.processed).named("contact_cwf19l1_acetyl_access"),
    Delivery(incoming=client.processed, ready=acetyl_nuclear, speed=0.5 / T).named(
        "contact_cwf19l1_acetyl_entry"
    ),
    Delivery(incoming=acetyl_nuclear, ready=client.processed, speed=0.5 / T).named(
        "contact_cwf19l1_acetyl_return"
    ),
    Access(pool=acetyl_nuclear).named("contact_cwf19l1_acetyl_nuclear_access"),
    Contact(
        incoming=acetyl_nuclear, existing=peer, occupied=acetyl_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_cwf19l1_acetyl_pair"),
)

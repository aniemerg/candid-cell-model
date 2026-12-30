"""Reversible occupancy of free EIF4A3 by either terminal form of human NRDE2."""
from cellmodel import T, U
from runs.contributions.bl_nta_nrde2 import client
from runs.contributions.l04_magohb import free as peer
from runs.contributions.l09_turnover import Access
from runs.expression_sources import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.partner_binding import Contact


# Human UniProtKB 2026_04 NRDE2 Q9H7Z3 and EIF4A3 P38919. PMID 30538148. Human NRDE2
# associates with EIF4A3. A direct interface is unresolved. CWC22 can recruit EIF4A3 during
# exon junction complex formation (PMID 25870412). Consider the free nuclear helicase before
# CWC22 recruitment.
# Reserve only the free EIF4A3 that CWC22 could recruit for exon junction complex assembly.
# Keep staged and deposited readers with their existing owners.
# The isolated pair and mutual exclusion are hypotheses. Keep the two terminal forms
# kinetically identical. Each occupied U retains one U of each participant and protects both
# from free-chain loss. Release returns their original identities.
# Borrow the encounter and release scales of partner_binding.Contact in 1/(U T) and 1/T. Their
# assumed ratio of release to association is 4 U. No affinity was measured here.
# Assume reversible nuclear exchange of each free chain on the translation completion scale of
# 1/T. The import and return coefficients are illustrative. Carriers and energy are implicit.
# Only the returned cytosolic chain is again subject to its original free-chain loss.

start = {}
plain_nuclear = cell.stock(nucleus, "contact_nrde2_plain_nuclear", U)
start[plain_nuclear] = 0 * U
plain_held = cell.stock(nucleus, "contact_nrde2_plain_held", U)
start[plain_held] = 0 * U
acetyl_nuclear = cell.stock(nucleus, "contact_nrde2_acetyl_nuclear", U)
start[acetyl_nuclear] = 0 * U
acetyl_held = cell.stock(nucleus, "contact_nrde2_acetyl_held", U)
start[acetyl_held] = 0 * U

parts = (
    Access(pool=peer).named("contact_nrde2_peer_access"),
    Access(pool=client.plain).named("contact_nrde2_plain_access"),
    Delivery(incoming=client.plain, ready=plain_nuclear, speed=0.5 / T).named(
        "contact_nrde2_plain_entry"
    ),
    Delivery(incoming=plain_nuclear, ready=client.plain, speed=0.5 / T).named(
        "contact_nrde2_plain_return"
    ),
    Access(pool=plain_nuclear).named("contact_nrde2_plain_nuclear_access"),
    Contact(
        incoming=plain_nuclear, existing=peer, occupied=plain_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_nrde2_plain_pair"),
    Access(pool=client.processed).named("contact_nrde2_acetyl_access"),
    Delivery(incoming=client.processed, ready=acetyl_nuclear, speed=0.5 / T).named(
        "contact_nrde2_acetyl_entry"
    ),
    Delivery(incoming=acetyl_nuclear, ready=client.processed, speed=0.5 / T).named(
        "contact_nrde2_acetyl_return"
    ),
    Access(pool=acetyl_nuclear).named("contact_nrde2_acetyl_nuclear_access"),
    Contact(
        incoming=acetyl_nuclear, existing=peer, occupied=acetyl_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_nrde2_acetyl_pair"),
)

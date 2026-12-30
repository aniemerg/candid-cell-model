"""Reversible occupancy of free PPIL1 by either terminal form of human N4BP2L2."""
from cellmodel import T, U
from runs.contributions.bl_nta_n4bp2l2 import client
from runs.contributions.l04_major_c import ppil1 as peer
from runs.contributions.l09_turnover import Access
from runs.expression_sources import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.partner_binding import Contact


# Human UniProtKB 2026_04 N4BP2L2 Q92802 and PPIL1 Q9Y3C6. PMID 32296183. HuRI reports the
# human N4BP2L2 and PPIL1 pair. PPIL1 belongs to the human spliceosome (PMID 28076346).
# Consider PPIL1 before capture in the spliceosome. An isolated encounter does not establish a
# change in isomerase activity.
# The held PPIL1 is unavailable for the CDC40-containing major C particle or free-chain loss
# until release. The contact leaves assembled particles intact.
# The isolated pair and mutual exclusion are hypotheses. Keep the two terminal forms
# kinetically identical. Each occupied U retains one U of each participant and protects both
# from free-chain loss. Release returns their original identities.
# Borrow the encounter and release scales of partner_binding.Contact in 1/(U T) and 1/T. Their
# assumed ratio of release to association is 4 U. No affinity was measured here.
# Assume reversible nuclear exchange of each free chain on the translation completion scale of
# 1/T. The import and return coefficients are illustrative. Carriers and energy are implicit.
# Only the returned cytosolic chain is again subject to its original free-chain loss.

start = {}
plain_nuclear = cell.stock(nucleus, "contact_n4bp2l2_plain_nuclear", U)
start[plain_nuclear] = 0 * U
plain_held = cell.stock(nucleus, "contact_n4bp2l2_plain_held", U)
start[plain_held] = 0 * U
acetyl_nuclear = cell.stock(nucleus, "contact_n4bp2l2_acetyl_nuclear", U)
start[acetyl_nuclear] = 0 * U
acetyl_held = cell.stock(nucleus, "contact_n4bp2l2_acetyl_held", U)
start[acetyl_held] = 0 * U

parts = (
    Access(pool=client.plain).named("contact_n4bp2l2_plain_access"),
    Delivery(incoming=client.plain, ready=plain_nuclear, speed=0.5 / T).named(
        "contact_n4bp2l2_plain_entry"
    ),
    Delivery(incoming=plain_nuclear, ready=client.plain, speed=0.5 / T).named(
        "contact_n4bp2l2_plain_return"
    ),
    Access(pool=plain_nuclear).named("contact_n4bp2l2_plain_nuclear_access"),
    Contact(
        incoming=plain_nuclear, existing=peer, occupied=plain_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_n4bp2l2_plain_pair"),
    Access(pool=client.processed).named("contact_n4bp2l2_acetyl_access"),
    Delivery(incoming=client.processed, ready=acetyl_nuclear, speed=0.5 / T).named(
        "contact_n4bp2l2_acetyl_entry"
    ),
    Delivery(incoming=acetyl_nuclear, ready=client.processed, speed=0.5 / T).named(
        "contact_n4bp2l2_acetyl_return"
    ),
    Access(pool=acetyl_nuclear).named("contact_n4bp2l2_acetyl_nuclear_access"),
    Contact(
        incoming=acetyl_nuclear, existing=peer, occupied=acetyl_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_n4bp2l2_acetyl_pair"),
)

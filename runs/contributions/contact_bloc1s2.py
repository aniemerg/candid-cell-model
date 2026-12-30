"""Reversible occupancy of free BLOC1S1 by either terminal form of human BLOC1S2."""
from cellmodel import T, U
from runs.contributions.bl_nta_bloc1s2 import client
from runs.contributions.partner_bloc1s1 import free as peer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.partner_binding import Contact


# Human UniProtKB 2026_04 BLOC1S2 Q6QNY1 and BLOC1S1 P78537. PMID 15102850, PMID 22203680.
# Direct interactions between human BLOC1S2 and BLOC1S1 have been reported. Both belong to
# BLOC-1. Consider soluble subunits before stable incorporation. Binary association does not
# imply a complete scaffold. BLOC1S1 also has a reported binary contact with dynactin subunit
# DCTN2 (HuRI, PMID 32296183).
# Hold only the soluble BLOC1S1 otherwise available to DCTN2. Leave preassembled BLOC-1
# trimers, scaffold and lysosomal complexes untouched.
# The isolated pair and mutual exclusion are hypotheses. Keep the two terminal forms
# kinetically identical. Each occupied U retains one U of each participant and protects both
# from free-chain loss. Release returns their original identities.
# Borrow the encounter and release scales of partner_binding.Contact in 1/(U T) and 1/T. Their
# assumed ratio of release to association is 4 U. No affinity was measured here.

start = {}
plain_held = cell.stock(cytosol, "contact_bloc1s2_plain_held", U)
start[plain_held] = 0 * U
acetyl_held = cell.stock(cytosol, "contact_bloc1s2_acetyl_held", U)
start[acetyl_held] = 0 * U

parts = (
    Access(pool=client.plain).named("contact_bloc1s2_plain_access"),
    Contact(
        incoming=client.plain, existing=peer, occupied=plain_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_bloc1s2_plain_pair"),
    Access(pool=client.processed).named("contact_bloc1s2_acetyl_access"),
    Contact(
        incoming=client.processed, existing=peer, occupied=acetyl_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_bloc1s2_acetyl_pair"),
)

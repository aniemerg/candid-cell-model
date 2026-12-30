"""Reversible occupancy of free PDZD11 by either terminal form of human PLEKHA5."""
from cellmodel import T, U
from runs.contributions.bl_nta_plekha5 import client
from runs.contributions.l05_pdzd11 import free as peer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.partner_binding import Contact


# Human UniProtKB 2026_04 PLEKHA5 Q9HAU0 and PDZD11 Q5EBL8. PMID 25416956, PMID 32296183. The
# human binary maps HI-II-14 and HuRI report this pair. The related PLEKHA7 recruits PDZD11 at
# epithelial junctions (PMID 30463011). Consider a soluble encounter before junctional
# docking. The reports do not establish a shared binding site.
# Assume occupancy delays PLEKHA7 recruitment of free PDZD11. PDZD11 already docked at the
# junction or holding a cargo remains with that assembly.
# The isolated pair and mutual exclusion are hypotheses. Keep the two terminal forms
# kinetically identical. Each occupied U retains one U of each participant and protects both
# from free-chain loss. Release returns their original identities.
# Borrow the encounter and release scales of partner_binding.Contact in 1/(U T) and 1/T. Their
# assumed ratio of release to association is 4 U. No affinity was measured here.

start = {}
plain_held = cell.stock(cytosol, "contact_plekha5_plain_held", U)
start[plain_held] = 0 * U
acetyl_held = cell.stock(cytosol, "contact_plekha5_acetyl_held", U)
start[acetyl_held] = 0 * U

parts = (
    Access(pool=client.plain).named("contact_plekha5_plain_access"),
    Contact(
        incoming=client.plain, existing=peer, occupied=plain_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_plekha5_plain_pair"),
    Access(pool=client.processed).named("contact_plekha5_acetyl_access"),
    Contact(
        incoming=client.processed, existing=peer, occupied=acetyl_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_plekha5_acetyl_pair"),
)

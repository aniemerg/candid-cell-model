"""Reversible occupancy of free LSM3 by either terminal form of human LSM12."""
from cellmodel import T, U
from runs.contributions.bl_nta_lsm12 import client
from runs.contributions.l04_lsm2 import third as peer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.partner_binding import Contact


# Human UniProtKB 2026_04 LSM12 Q3MHD2 and LSM3 P62310. PMID 32296183. HuRI reports the human
# LSM12 and LSM3 pair. LSM3 participates in LSm rings for mRNA decay and U6 RNA handling
# (human U6 particle, PMID 26912367). Consider LSM3 before association with LSM2. Binding
# alone does not assign LSM12 a structural role in the ring.
# An LSM12 contact withholds LSM3 from LSM2 pairing. When further subunits are available this
# limits assembly of the alternative decay and U6 rings. Preexisting rings retain their
# original subunits.
# The isolated pair and mutual exclusion are hypotheses. Keep the two terminal forms
# kinetically identical. Each occupied U retains one U of each participant and protects both
# from free-chain loss. Release returns their original identities.
# Borrow the encounter and release scales of partner_binding.Contact in 1/(U T) and 1/T. Their
# assumed ratio of release to association is 4 U. No affinity was measured here.

start = {}
plain_held = cell.stock(cytosol, "contact_lsm12_plain_held", U)
start[plain_held] = 0 * U
acetyl_held = cell.stock(cytosol, "contact_lsm12_acetyl_held", U)
start[acetyl_held] = 0 * U

parts = (
    Access(pool=peer).named("contact_lsm12_peer_access"),
    Access(pool=client.plain).named("contact_lsm12_plain_access"),
    Contact(
        incoming=client.plain, existing=peer, occupied=plain_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_lsm12_plain_pair"),
    Access(pool=client.processed).named("contact_lsm12_acetyl_access"),
    Contact(
        incoming=client.processed, existing=peer, occupied=acetyl_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_lsm12_acetyl_pair"),
)

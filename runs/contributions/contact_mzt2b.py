"""Reversible occupancy of free TUBGCP2 by either terminal form of human MZT2B."""
from cellmodel import T, U
from runs.contributions.bl_nta_mzt2b import client
from runs.contributions.l01_tubgcp3 import two as peer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.partner_binding import Contact


# Human UniProtKB 2026_04 MZT2B Q6NZ67 and TUBGCP2 Q9BSJ2. PMID 20360068, PMID 39321809.
# Reviewed human MZT2B records a contact with TUBGCP2 in the gamma-tubulin ring complex. The
# structure supports contact in the assembly. An earlier soluble pair with free TUBGCP2,
# before GCP3 pairing, is a hypothesis. Do not assign nucleation activity to the pair.
# Assume the soluble encounter transiently withholds GCP2 from GCP3 pairing. Use only free
# GCP2. Its initial amount and nominal source are zero. An input such as the optional TUBGCP2
# hepatocyte RNA profile is required.
# The isolated pair and mutual exclusion are hypotheses. Keep the two terminal forms
# kinetically identical. Each occupied U retains one U of each participant and protects both
# from free-chain loss. Release returns their original identities.
# Borrow the encounter and release scales of partner_binding.Contact in 1/(U T) and 1/T. Their
# assumed ratio of release to association is 4 U. No affinity was measured here.

start = {}
plain_held = cell.stock(cytosol, "contact_mzt2b_plain_held", U)
start[plain_held] = 0 * U
acetyl_held = cell.stock(cytosol, "contact_mzt2b_acetyl_held", U)
start[acetyl_held] = 0 * U

parts = (
    Access(pool=client.plain).named("contact_mzt2b_plain_access"),
    Contact(
        incoming=client.plain, existing=peer, occupied=plain_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_mzt2b_plain_pair"),
    Access(pool=client.processed).named("contact_mzt2b_acetyl_access"),
    Contact(
        incoming=client.processed, existing=peer, occupied=acetyl_held,
        association=0.25 / (U * T), release=1 / T,
    ).named("contact_mzt2b_acetyl_pair"),
)

"""PMIDs 15146077 and 16096647. Human U11-associated 59K
contacts 65K on U12. Resolve a supplemental U11 cohort carrying
its other U11 factors but awaiting PDCD7. The resulting bridge
uses the existing RNPC3-bearing U12. Assume this cohort still
needs 20K and 31K before productive minor intron recognition.
The original l01_u12 route includes these components implicitly.

Replace an equal complete U11 input. Vary 59K for U12 allocation
and downstream ZMAT5 use. Count one PDCD7 in U11 after binding
and in every di-particle through recycling. Closed protein pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_rnpc3 import BridgeLoading, particles
from runs.contributions.l04_zcrb1 import before20
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


free, partial, loaded = (cell.stock(nucleus, key, U) for key in (
    "available_pdcd7", "minor_u11_before_59k", "u11_59k_before_20k_31k",
))
parts: tuple[Component, ...] = (
    # Match 65K exchange before stable U11/U12 pairing.
    BridgeLoading(cap=partial, partner=free, occupied=loaded,
                  association=10 / (U * T), dissociation=0.1 / T).named("pdcd7_u11"),
    Access(pool=loaded).named("pdcd7_u11_access"),
    particles.MinorParticlePairing(u11=loaded, u12=particles.u12,
                                   paired=before20).named("pdcd7_rnpc3_bridge"),
)
start: dict[Stock, Quantity] = {free: 0 * U, partial: 0 * U, loaded: 0 * U}

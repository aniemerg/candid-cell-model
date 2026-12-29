"""Q2VWA4. PMC3177318 Fig 6, BMP-responsive ID1 reporter
and co-immunoprecipitation. Represent a conditional neural SKOR2
cohort paired with HDAC1 before contact with SMAD1-bearing DNA.
Assume association silences the occupied site without removing
SMADs. No direct catalytic step, SMAD9 effect or TGF-beta
response inferred. Borrow SKOR1 timing of 1 T at unit inputs
and 2 T residence for both contacts.

Compare free HDAC1 and ID1 available to E47 with equal nuclear
SMAD1 trimer and varying SKOR2. Include the repressed site in
the ID1 promoter, two SMAD1, one SMAD4 and four phosphate
balances, plus one SKOR2 and HDAC1 each there and in the pair.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_smad9_id1 import first
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


free, pair, repressed = (cell.stock(nucleus, key, U) for key in (
    "available_skor2", "skor2_hdac1", "id1_smad1_skor2_hdac1",
))
parts: tuple[Component, ...] = (
    Access(pool=pair).named("skor2_pair_access"),
    Access(pool=first).named("id1_smad1_access"),
    CapPartner(cap=free, partner=hdac, occupied=pair, association=1 / (U * T)).named("skor2_hdac1_pair"),
    CapPartner(cap=first, partner=pair, occupied=repressed, association=1 / (U * T)).named("skor2_id1"),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, repressed: 0 * U}

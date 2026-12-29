"""PMID 20657587 resolves DNA-dependent MSL3 chromodomain
binding to H4K20me1. K16 acetylation antagonizes that contact.
Condition on DNA-presented tails without K16 acetylation in the
eligible K20 pool. K16 and K20 joint occupancy is not resolved
elsewhere. Assume MSL3 released during KAT8 transfer to NSL
retains this reader function independently of intact MSL.

At equal initial KAT8:MSL3 vary NSL assembly for L3MBTL1 bridges
and K20 available to PHF8. Count one MSL3 and one K20me1 in
each retained complex. Return both intact before KAT8 exchange.
Do not add a second acetylation reaction or release the methyl mark.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_nsl import msl3
from runs.contributions.l07_l3mbtl1 import h4k20me1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MslThreeReading(NucleosomeContact):
    source = "Borrow nuclear reader 1/(U T) contact and 2 T residence with DNA permissive."


held = cell.stock(nucleus, "msl3_dna_h4k20me1", U)
parts: tuple[Component, ...] = (
    Access(pool=msl3).named("released_msl3_access"),
    MslThreeReading(reader=msl3, free=h4k20me1, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}

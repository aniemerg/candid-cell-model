"""O75554, PMIDs 28781166 and 28838205. Human B particle and
biochemical data support FBP21 association with Brr2 and decreased
U4/U6 unwinding. Model this interval after stabilization, within the
committed cohort. Use the limiting case of no unwinding until WBP4
dissociates. Do not infer a measured inhibition constant or a second
ATP-consuming reaction. Preserve the original SNRNP200 release step.

Compare 0 and 1 U nuclear WBP4 at matched committed input for U4
recycling and KIN17 recruitment. Count held in WBP4, U4, U5 and U6
totals. No additional spliced RNA is created.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_u46 as particles
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class BParticleRestraint(CapPartner):
    source = "Assume 2/T capture at unit WBP4 to match unwinding, and 2 T residence."


free = cell.stock(nucleus, "available_wbp4", U)
held = cell.stock(nucleus, "wbp4_committed_u4_u6_u5", U)
parts: tuple[Component, ...] = (
    Access(pool=particles.pre_b).named("committed_u4_u6_u5_access"),
    BParticleRestraint(cap=particles.pre_b, partner=free, occupied=held),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

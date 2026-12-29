"""P51800 RHEA:29823. Optional basolateral ClC-Ka.
PMIDs 11734858 and 12111250 support barttin-dependent channels.
doi:10.1152/physrev.00047.2017 summarizes activation of both human
isoforms by millimolar external calcium. Match ClC-Kb gating and
delivery for an isolated partner competition scenario, without
asserting equal measured kinetics or uniform nephron distribution.

At equal available barttin, compare ClC-Kb assembly and NKCC1
transport after a ClC-Ka chain pulse. Assume two barttin per dimer
for both isoforms. Conserve chains over the delivery window and sum
chloride across serosal bath and cytosol. Calcium is nondepleting.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_clcnkb import RenalChloride, barttin, bath, chloride_in, chloride_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


chain = cell.stock(cytosol, "available_clcnka", U)
channel = cell.stock(cytosol, "basolateral_clcnka_barttin", U)
route = RenalChloride(chain=chain, accessory=barttin, channel=channel, calcium=bath,
                      inside=chloride_in, outside=chloride_out).named("clcnka_delivery")
# At two U of each chain, permit two nominal two-barttin requests per T.
parts: tuple[Component, ...] = (route, Access(pool=barttin).named("barttin_access"))
start: dict[Stock, Quantity] = {chain: 0 * U, channel: 0 * U}

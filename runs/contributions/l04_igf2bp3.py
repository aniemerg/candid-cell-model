"""R-HSA-428287 and PMID 9891060, developmental IGF2 regulation.

Test the repressive context only, with no constitutive IGF2BP3 supply.
Assume exclusive occupancy on the leader-3 message and rapid exchange
on the same timescale as IMP2. No competitive displacement of committed
ribosomes. Only the IMP2-bound state supplies the existing translation
increment. The sum of free and both occupied messages stays constant.
One IMP3 binding equivalent returns on release. No localization inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_igf2bp2 as leader
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IMP3Binding(leader.LeaderThreeBinding):
    source = "R-HSA-428287. Borrow IMP2 rates for matched comparison, no affinity ranking."


free = cell.stock(cytosol, "available_igf2bp3", U)
bound = cell.stock(cytosol, "igf2bp3_igf2_leader3", U)
parts: tuple[Component, ...] = (
    Access(pool=leader.message).named("igf2_leader3_access"),
    IMP3Binding(factor=free, message=leader.message, occupied=bound),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

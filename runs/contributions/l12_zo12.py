"""PMID 17897942 supports PDZ2-mediated ZO1:ZO2 interaction.
Select two neighboring claudin tails already engaged by PDZ1,
a limiting case for lateral organization. Represent the ZO1
actin contact only, leaving additional links unresolved.

Compare ZO3 pairing and ZO2-mediated YAP entry at matched free
tail supply, varying PDZ2 pairing. Both states retain two tails,
one TJP1 and one TJP2. Linked also retains one polymerized ACTB.
No direct permeability measurement or strand length inference.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tjp2 import junction
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_zo_pair import IndirectRecruitment, docked, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateralZoPair(IndirectRecruitment):
    source = (
        "Assume either partner leaves its tail only after separation. "
        "Borrow ZO1:ZO3 encounter 1/(U T), separation 0.5/T and "
        "ACTB linkage 0.25/(U T) with release at 1/T."
    )


pair = cell.stock(cytosol, "two_claudins_tjp1_tjp2", U)
linked = cell.stock(cytosol, "two_claudins_tjp1_tjp2_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=junction).named("claudin_tjp2_access"),
    Access(pool=pair).named("zo12_lateral_access"),
    LateralZoPair(mobile=junction, sites=docked, docked=pair, polymer=filament, linked=linked),
)
start: dict[Stock, Quantity] = {pair: 0 * U, linked: 0 * U}

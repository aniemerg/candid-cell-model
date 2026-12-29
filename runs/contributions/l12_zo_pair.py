"""PMC2168087, claudin-transfected L cells. Select indirect
ZO-3 recruitment via ZO-1 PDZ2 in parallel with direct PDZ1
capture. Assume only one claudin tail is needed and the ZO-1
actin-binding region remains accessible. Require ACTB release
before pair dissociation. Exclude concurrent Tuba engagement.

Compare PATJ recruitment and Tuba access as ZO-3 varies with a
fixed number of tails. Both new states retain one claudin, ZO-1
and ZO-3 each. Only linked additionally holds one ACTB unit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_tjp1 import JunctionalLink, docked, filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tjp3 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IndirectRecruitment(JunctionalLink):
    source = (
        "Borrow direct junction docking 1/(U T) and 2 T residence "
        "for PDZ pairing. Preserve ZO-1 linkage 0.25/(U T) and 1/T "
        "release to isolate the additional recruitment order."
    )


pair = cell.stock(cytosol, "claudin_tjp1_tjp3", U)
linked = cell.stock(cytosol, "claudin_tjp1_tjp3_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=mobile).named("mobile_tjp3_access"),
    Access(pool=pair).named("tjp1_tjp3_pair_access"),
    IndirectRecruitment(mobile=mobile, sites=docked, docked=pair, polymer=filament, linked=linked),
)
start: dict[Stock, Quantity] = {pair: 0 * U, linked: 0 * U}

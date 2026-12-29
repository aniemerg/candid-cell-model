"""Calsarcin-1 competes with CSRP3 in a cardiac Z-disc pulse.

Q9NPC6, PMID 15582318 supports telethonin binding and PMID 11114196
supports calcineurin interaction. Select MYOZ2 for the cardiac or
slow muscle context. Use existing telethonin and calcineurin A
opportunities without requiring expression of fast muscle isoforms.

At fixed CSRP3 vary MYOZ2 and compare CSRP3 localization and free
PPP3CA. Both scaffold states retain one telethonin contact and one
MYOZ2, with one additional catalytic subunit in the ternary state.
This resolves recruitment alone.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_myoz3 import ZDiscRecruitment, sites, calcineurin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CardiacCalsarcin(ZDiscRecruitment):
    source = (
        "Assume sequential compatible contacts with CSRP3-like 1/(U T) "
        "association and 2 T residence. Protect bound scaffold until release."
    )


free, docked, joint = (cell.stock(cytosol, name, U) for name in (
    "mobile_myoz2", "tcap_myoz2", "tcap_myoz2_ppp3ca",
))
parts: tuple[Component, ...] = (
    CardiacCalsarcin(mobile=free, sites=sites, docked=docked, calcineurin=calcineurin, joint=joint),
    Access(pool=free).named("myoz2_mobile_access"),
    Access(pool=docked).named("myoz2_docked_access"),
    synthesis(free, 0 * U / T, source="Optional cardiac MYOZ2 supply."),
    degradation(free, 0.1 / T, source="Borrow free MYOZ3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U, joint: 0 * U}

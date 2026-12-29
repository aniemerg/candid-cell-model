"""R-HSA-4719423. At fixed THRA1 response sites and T3, vary
SUMO3 charging and follow SUMO1 spared and CBP availability. Count
one receptor and positive element in each state, one SUMO3 on this
branch and one T3 in each ligand-occupied state. Release UBC9 intact.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.acetylation import crebbp
from runs.contributions.l09_arf import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_sumo3 import charged
from runs.contributions.l10_thra import (
    ThraTransfer, ThraRecruitment, ThyroidOccupancy, pias2b, t3, waiting,
)
from runs.nuclear_inventory import cell, nucleus


class ThraThreeTransfer(ThraTransfer):
    source = (
        "R-HSA-4719423 PIAS2 isoform 2. PMID 22930759 supports "
        "ligand-independent THRA modification and SUMO3 involvement "
        "in positive T3 response. Assume competing single marks at "
        "the SUMO1 rate 1/(U² T), no double tagging on this pulse."
    )


class ThraThreeRecruitment(ThraRecruitment):
    source = (
        "Assume tagged THRA can recruit CBP after T3 binding at the "
        "same 1/(U T) encounter and 0.5/T release rates as SUMO1. "
        "Reporter dependence alone does not establish sufficiency."
    )


marked = cell.stock(nucleus, "positive_tre_sumo3_thra1", U)
occupied = cell.stock(nucleus, "positive_tre_t3_sumo3_thra1", U)
active = cell.stock(nucleus, "positive_tre_t3_sumo3_thra1_cbp", U)
parts: tuple[Component, ...] = (
    ThraThreeTransfer(receptor=waiting, tagged=marked, ligase=pias2b, donor=charged, discharged=free),
    ThyroidOccupancy(reader=t3, free=marked, bound=occupied).named("sumo3_thra_t3"),
    ThraThreeRecruitment(reader=crebbp, free=occupied, bound=active),
    Access(pool=occupied).named("sumo3_thra1_t3_access"),
    Access(pool=waiting).named("positive_thra1_access"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, occupied: 0 * U, active: 0 * U}

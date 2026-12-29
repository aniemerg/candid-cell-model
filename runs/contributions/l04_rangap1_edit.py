"""PMID 17099698, human SENP1 with SUMO1-conjugated RanGAP1.
Restrict cleavage to the soluble nuclear-accessible chain pool in
l10_ubc9_k14. RanBP2 association can protect the conjugate (review
PMC7717128). Leave envelope dimer editing to l08_ran_fusion.
Compare XPOT unloading at matched tagged-chain pulse across SENP1
amounts. Each hydrolysis recovers one chain and one mature SUMO1,
whereas envelope recruitment removes two tagged chains per dimer.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l07_topors import Sin3aReset, released
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_senp import senp1
from runs.contributions.l10_ubc9_k14 import tag_gap, gap


class AccessibleRanGapReset(Sin3aReset):
    source = "Borrow SIN3A editing 1/(U T) for exposed conjugate. Retain SENP1 and buffer water."


parts: tuple[Component, ...] = (
    Access(pool=tag_gap).named("accessible_rangap1_sumo_access"),
    AccessibleRanGapReset(protease=senp1, tagged=tag_gap, plain=gap, sumo=released),
)
start: dict[Stock, Quantity] = {}

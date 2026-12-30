"""Human OTUB1 in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, OTUB1 (Q96FW1), UBE2D1 (P51668).
OTUB1 associates with the ubiquitin-conjugating enzyme UBE2D1. Assess a reversible
encounter with the uncharged enzyme as a hypothesis. Neither preference for this state
nor charging inhibition follows from binding. PMID 20725033, 22325355, 22367539 and
HuRI PMID 32296183.
N-terminal evidence, OTUB1 PMID 19413330. Detection assigns no kinetic selectivity.

Occupancy temporarily withholds one free UBE2D1 from charging. No charged conjugate is
removed and no ubiquitin bond is made or broken.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l09_ube2d1 import site as target
from runs.contributions.bl_nta_otub1 import client as otub1


parts, start = connect(
    "otub1", (
        ("OTUB1", otub1),
    ), target,
    association=0.25 / (U * T), release=2 / T,
    exchange=(0.5 / T, 0.5 / T),
)

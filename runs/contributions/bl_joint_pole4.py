"""Human POLE4 in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, POLE4 (Q9NR33), POLE3 (Q9NRF9).
POLE4 and POLE3 form an early pair in DNA polymerase epsilon assembly. POLE3 is also a
partner of CHRAC1 in chromatin remodeling. The two-chain pair does not have polymerase
activity. PMID 10801849, 10880450.
N-terminal evidence, POLE4 PMID 19413330. Detection assigns no kinetic selectivity.

One free POLE3 bound by POLE4 is unavailable to CHRAC1. Assume mutually exclusive
contacts. No DNA synthesis is assigned to the pair.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l07_chrac1 import pole as target
from runs.contributions.bl_nta_pole4 import client as pole4


parts, start = connect(
    "pole4", (
        ("POLE4", pole4),
    ), target,
    association=1 / (U * T), release=2 / T,
    exchange=(0.5 / T, 0.5 / T),
    share_partner=True,
)

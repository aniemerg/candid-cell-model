"""Human TOM1 in a shared cytosol cohort.

Reviewed UniProtKB 2026_04, TOM1 (O60784), ZFYVE16 (Q7Z3T8).
ZFYVE16 (endofin) recruits TOM1 to endosomes through their interaction. Consider
endofin already docked on the cytosolic face, retaining its lipid anchor. Any
exclusion of a second endofin partner is a modeling assumption. PMID 14613930.
N-terminal evidence, TOM1 PMID 34639033 Table S1 A-431 control row 1261. Detection
assigns no kinetic selectivity.

One occupied endofin retains its PI3P while recruiting TOM1. Returning the intact
lipid-bound scaffold permits other docking again. Exclusion is assumed.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l09_zfyve16 import docked as target
from runs.contributions.bl_nta_tom1 import client as tom1


parts, start = connect(
    "tom1", (
        ("TOM1", tom1),
    ), target,
    association=0.25 / (U * T), release=2 / T,
)

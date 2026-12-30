"""Human ZNF277 in a shared cytosol cohort.

Reviewed UniProtKB 2026_04, ZNF277 (Q9NRM2), RPS2 (P15880).
ZNF277 binds soluble RPS2 outside the ribosome. The interaction competes with binding
of PRMT3 to RPS2. Restrict the pair to free RPS2. No change to assembled ribosomes or
methylation chemistry is implied. PMID 30530495.
N-terminal evidence, ZNF277 PMID 22814378. Detection assigns no kinetic selectivity.

The soluble RPS2 held by ZNF277 cannot enter PRMT3 capture. Count it in total RPS2.
Release returns the same unmethylated chain without a methyl transfer.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l09_prmt3 import substrate as target
from runs.contributions.bl_nta_znf277 import client as znf277


parts, start = connect(
    "znf277", (
        ("ZNF277", znf277),
    ), target,
    association=0.25 / (U * T), release=2 / T,
)

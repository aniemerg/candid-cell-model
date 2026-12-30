"""Human RBSN in a shared cytosol cohort.

Reviewed UniProtKB 2026_04, RBSN (Q9H1K0), VPS45 (Q9NRW7).
Human rabenosyn-5 (RBSN) interacts with VPS45 in endosomal trafficking. A soluble
encounter of RBSN with VPS45 before recruitment to a larger sorting assembly is a
simplifying hypothesis. PMID 11062261, 15020713, 16034420.
N-terminal evidence, RBSN PMID 22814378. Detection assigns no kinetic selectivity.

Temporarily reserve one free VPS45 for RBSN, delaying any sorting-site commitment.
Release restores the same free VPS45. This exclusive occupancy is hypothetical.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l11_vps45 import free as target
from runs.contributions.bl_nta_rbsn import client as rbsn


parts, start = connect(
    "rbsn", (
        ("RBSN", rbsn),
    ), target,
    association=0.25 / (U * T), release=2 / T,
)

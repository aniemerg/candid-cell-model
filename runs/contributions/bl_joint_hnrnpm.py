"""Human HNRNPM in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, HNRNPM (P52272), HNRNPF (P52597).
Human binary maps report the HNRNPM and HNRNPF pair. Both occur in spliceosome C
preparations. A soluble pair before recruitment to a larger RNA-protein complex would
be hypothetical. HI-II-14 PMID 25416956, HuRI PMID 32296183, spliceosome PMID
11991638.
N-terminal evidence, HNRNPM PMID 19413330. Detection assigns no kinetic selectivity.

Assume one bound HNRNPF cannot simultaneously associate with HNRNPH1. Binary evidence
does not establish that the contacts exclude one another in a cell.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l04_hnrnpf import f as target
from runs.contributions.bl_nta_hnrnpm import client as hnrnpm


parts, start = connect(
    "hnrnpm", (
        ("HNRNPM", hnrnpm),
    ), target,
    association=0.25 / (U * T), release=2 / T,
    exchange=(1 / T, 0.25 / T),
)

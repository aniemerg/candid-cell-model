"""Human PPIL3 in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, PPIL3 (Q9H2H8), SLU7 (O95391).
PPIL3 and SLU7 have a reported human binary interaction. Both proteins occur in
spliceosome assemblies. A free pair before spliceosome recruitment would be a
hypothesis. No catalytic consequence of pairing is established. HI-II-14 PMID
25416956, human spliceosome PMID 11991638, 10197984.
N-terminal evidence, PPIL3 PMID 19413330. Detection assigns no kinetic selectivity.

Assume soluble PPIL3 can transiently reduce free SLU7 available for spliceosome
engagement. The binary assay does not establish exclusion or a change to catalysis.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l04_dhx8 import slu7 as target
from runs.contributions.bl_nta_ppil3 import client as ppil3


parts, start = connect(
    "ppil3", (
        ("PPIL3", ppil3),
    ), target,
    association=0.25 / (U * T), release=2 / T,
    exchange=(0.5 / T, 0.5 / T),
)

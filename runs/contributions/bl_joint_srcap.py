"""Human ACTR6 in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, ACTR6 (Q9GZN1).
ACTR6 is a subunit of the human SRCAP complex, which can exchange histone H2A for
H2A.Z. The chain alone does not perform exchange. PMID 15647280, 20473270, 30337683.
N-terminal evidence, ACTR6 PMID 19413330. Detection assigns no kinetic selectivity.

Require free ACTL6A as well as ACTR6 to supply one incomplete SRCAP set. YEATS4 and
CFDP1 must still join before histone exchange.
The assumed finite complementary unit contains the SRCAP remainder excluding ACTR6,
ACTL6A, YEATS4 and CFDP1.
Assume the commitment order ACTR6. This is an accounting choice, without a structural
claim about consecutive contacts. Each committed unit retains all previously
incorporated members for this pulse.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l10_srcap import remainder as target
from runs.contributions.bl_nta_actr6 import client as actr6
from runs.contributions.l07_npbaf import actl6a as final_partner


parts, start = connect(
    "srcap", (
        ("ACTR6", actr6),
    ), target,
    association=1 / (U * T), release=1 / T,
    exchange=(0.5 / T, 0.5 / T),
    support=0.25 * U, commit=1 / T,
    last=final_partner,
)

"""Human THOC3, THOC7 in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, THOC3 (Q96J01), THOC7 (Q6I9Y2).
THOC3 and THOC7 belong to the six-subunit THO module of TREX for mRNA export. Use one
THO repeat equivalent. Multiple repeats can associate in larger structures. A single
repeat must not be interpreted as the entire oligomer. PMID 15833825, 15998806,
33191911, 37020021.
N-terminal evidence, THOC3 PMID 22223895, THOC7 PMID 19413330. Detection assigns no
kinetic selectivity.

Assume one THO repeat and its matched ALY partner count as one available TREX scaffold
equivalent for RNA capture. Bound and free scaffold now sum to the initial cohort plus
new commitments.
The assumed finite complementary unit contains THOC1, THOC2, THOC5, THOC6 and an ALY
equivalent.
Assume the commitment order THOC3 then THOC7. This is an accounting choice, without a
structural claim about consecutive contacts. Each committed unit retains all
previously incorporated members for this pulse.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l04_trex_loading import free as target
from runs.contributions.bl_nta_thoc3 import client as thoc3
from runs.contributions.bl_nta_thoc7 import client as thoc7


parts, start = connect(
    "tho", (
        ("THOC3", thoc3),
        ("THOC7", thoc7),
    ), target,
    association=1 / (U * T), release=1 / T,
    exchange=(0.5 / T, 0.5 / T),
    support=0.25 * U, commit=1 / T,
)

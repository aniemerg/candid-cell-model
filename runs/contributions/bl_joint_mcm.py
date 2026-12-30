"""Human MCM3, MCM4, MCM5 in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, MCM3 (P25205), MCM4 (P33991), MCM5 (P33992).
MCM2 through MCM7 form a heterohexamer for replication licensing. The proposed ring
order places MCM3 next to MCM5. The ring is distinct from the two rings used at a
licensed origin. PMID 16899510, 17296731, 9305914.
N-terminal evidence, MCM3 PMID 19413330, MCM4 PMID 20068231, MCM5 PMID 19413330.
Detection assigns no kinetic selectivity.

One completed set enters the unloaded MCM2-7 pool. Licensing still needs two rings, an
occupied origin and its loading machinery. No loaded MCM or CMG is created here.
The assumed finite complementary unit contains MCM2 and MCM7.
Require the separately supplied MCM6 (Q14566) as a final shared input, outside that
complement.
Assume the commitment order MCM4 then MCM5 then MCM3. This is an accounting choice,
without a structural claim about consecutive contacts. Each committed unit retains all
previously incorporated members for this pulse.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l05_orc4 import mcm as target
from runs.contributions.bl_nta_mcm3 import client as mcm3
from runs.contributions.bl_nta_mcm4 import client as mcm4
from runs.contributions.bl_nta_mcm5 import client as mcm5
from runs.contributions.partner_mcm6 import free as final_partner


parts, start = connect(
    "mcm", (
        ("MCM4", mcm4),
        ("MCM5", mcm5),
        ("MCM3", mcm3),
    ), target,
    association=1 / (U * T), release=1 / T,
    exchange=(0.5 / T, 0.5 / T),
    support=1 * U, commit=1 / T,
    last=final_partner,
)

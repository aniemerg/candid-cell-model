"""Human HAUS3, HAUS5, HAUS8 in a shared cytosol cohort.

Reviewed UniProtKB 2026_04, HAUS3 (Q68CZ6), HAUS5 (O94927), HAUS8 (Q9BT25).
Human augmin contains HAUS1 through HAUS8 and participates in recruiting gamma-tubulin
complexes to spindle microtubules. Consider the soluble assembly before spindle
recruitment, without assigning a direct contact to each chain. PMID 19369198,
19427217, 30723163.
N-terminal evidence, HAUS3 PMID 19413330, HAUS5 PMID 34639033 Table S1 A-431 control
row 547, HAUS8 PMID 19413330. Detection assigns no kinetic selectivity.

New soluble augmin enters the existing spindle recruitment pool shared by the TPX2 and
EML3 routes. There is no direct microtubule growth term.
The assumed finite complementary unit contains HAUS2, HAUS4, HAUS6 and HAUS7.
Require the separately supplied HAUS1 (Q96CS2) as a final shared input, outside that
complement.
Assume the commitment order HAUS3 then HAUS5 then HAUS8. This is an accounting choice,
without a structural claim about consecutive contacts. Each committed unit retains all
previously incorporated members for this pulse.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l12_tpx2 import augmin as target
from runs.contributions.bl_nta_haus3 import client as haus3
from runs.contributions.bl_nta_haus5 import client as haus5
from runs.contributions.bl_nta_haus8 import client as haus8
from runs.contributions.partner_haus1 import free as final_partner


parts, start = connect(
    "augmin", (
        ("HAUS3", haus3),
        ("HAUS5", haus5),
        ("HAUS8", haus8),
    ), target,
    association=1 / (U * T), release=1 / T,
    support=1 * U, commit=1 / T,
    last=final_partner,
)

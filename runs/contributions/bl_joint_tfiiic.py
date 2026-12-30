"""Human GTF3C3, GTF3C5, GTF3C6 in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, GTF3C3 (Q9Y5Q9), GTF3C5 (Q9Y5Q8), GTF3C6 (Q969F1).
Human TFIIIC contains GTF3C1 through GTF3C6. GTF3C5 contacts GTF3C6. Recruitment of
the full factor participates in RNA polymerase III initiation. Complex Portal
CPX-2373, PMID 10373544, 17409385, 37418517.
N-terminal evidence, GTF3C3 PMID 22223895, GTF3C5 PMID 19413330, GTF3C6 PMID 21406692.
Detection assigns no kinetic selectivity.

One GTF3C3/4/5/6 allotment enters TFIIIC assembly. GTF3C1 and GTF3C2 remain separate
demands before promoter use.
The assumed finite complementary unit contains GTF3C4.
Assume the commitment order GTF3C3 then GTF3C5 then GTF3C6. This is an accounting
choice, without a structural claim about consecutive contacts. Each committed unit
retains all previously incorporated members for this pulse.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l06_tfiiic import others as target
from runs.contributions.bl_nta_gtf3c3 import client as gtf3c3
from runs.contributions.bl_nta_gtf3c5 import client as gtf3c5
from runs.contributions.bl_nta_gtf3c6 import client as gtf3c6


parts, start = connect(
    "tfiiic", (
        ("GTF3C3", gtf3c3),
        ("GTF3C5", gtf3c5),
        ("GTF3C6", gtf3c6),
    ), target,
    association=1 / (U * T), release=1 / T,
    exchange=(0.5 / T, 0.5 / T),
    support=1 * U, commit=1 / T,
)

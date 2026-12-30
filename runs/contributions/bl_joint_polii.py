"""Human POLR2F, POLR2H in a shared cytosol cohort.

Reviewed UniProtKB 2026_04, POLR2F (P61218), POLR2H (P52434).
POLR2F and POLR2H belong to all three major nuclear RNA polymerases. Consider only a
cytoplasmic precursor set for Pol II before nuclear delivery, one copy of each per
set. This is a possible allocation, not exclusive specificity. UniProtKB P61218 and
P52434, RNA polymerase II core annotations.
N-terminal evidence, POLR2F PMID 20068231, POLR2H PMID 19413330. Detection assigns no
kinetic selectivity.

Draw the shared cytosolic RPB4-RPB7 stalk before supplying one RPB1/4/5/6/7/8/10 set.
GPN2 must still supply RPB12 alongside the RPB3/11 pair. RPB2/9 remain separate later
inputs.
The assumed finite complementary unit contains RPB1, RPB5 and RPB10.
Assume the commitment order POLR2F then POLR2H. This is an accounting choice, without
a structural claim about consecutive contacts. Each committed unit retains all
previously incorporated members for this pulse.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l05_gpn2 import others as target
from runs.contributions.bl_nta_polr2f import client as polr2f
from runs.contributions.bl_nta_polr2h import client as polr2h
from runs.contributions.l04_polr2d import stalk as final_partner


parts, start = connect(
    "polii", (
        ("POLR2F", polr2f),
        ("POLR2H", polr2h),
    ), target,
    association=1 / (U * T), release=1 / T,
    support=1 * U, commit=1 / T,
    last=final_partner,
)

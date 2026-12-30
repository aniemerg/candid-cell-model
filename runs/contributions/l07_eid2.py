"""Intercept exchangeable phospho-SMAD3 before productive SMAD4 entry.

Q8N6I1, PMID 14612439 reports constitutive association strongest with
SMAD3 and impaired SMAD3-SMAD4 assembly. Model only the competing
dual-phosphorylated cohort, without inferring phospho-selectivity.
EID2 is nuclear. Resolve reversible entry of free activated SMAD3
in parallel with the existing lumped trimer route, drawing on rapid
nucleocytoplasmic exchange. Assume no reset on this short diversion,
no active extraction from trimers and one SMAD3 per EID2.

At fixed TGFBR1 activity and SMAD4 vary EID2, following nuclear trimer,
SMAD7 feedback and SERPINE1 output. Each free or held nuclear chain
retains two phosphates. SMAD4 remains available for other trimers.
EID2 loss applies only after dissociation. No additional phosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad7_pai import dual
from runs.nuclear_inventory import cell, nucleus


class SmadExchange(Component):
    source = "Assume 2 T exchange time each way as for SMAD7 traffic. Transport carriers implicit."
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    k = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=k * outside)
    leave = flow(source=inside, target=outside, rate=k * inside)


class EidCapture(NucleosomeContact):
    source = "PMID 14612439. Assume reversible association at 1/(U T) and 2 T residence."


eid, local, held = (cell.stock(nucleus, k, U) for k in ("free_eid2", "smad3_dual_p", "eid2_smad3_dual_p"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (eid, local, held)}
parts: tuple[Component, ...] = (
    pt.synthesis(eid, 0 * U / T, source="Optional nuclear EID2 supply."),
    pt.degradation(eid, 0.1 / T, source="Assume 10 T lifetime while free."),
    SmadExchange(outside=dual, inside=local).named("eid2_smadexchange"),
    EidCapture(reader=eid, free=local, bound=held),
    *(RemodelerAccess(pool=s).named(f"eid2_access_{i}") for i, s in enumerate((eid, local, dual))),
)


# EID2 (UniProt Q8N6I1, GO:0046332) supplies the nucleus pool read by EidCapture.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EID2", eid, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

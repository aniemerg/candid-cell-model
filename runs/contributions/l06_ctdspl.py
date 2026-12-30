"""At matched CDK4 and repressed FOXM1c compare free RB1
and E2F3 masking across nuclear CTDSPL input. Count the released
RB1 with other promoter-bound states. One phosphate was installed
per chain, so only one returns. No resetting of hyperphosphorylated RB.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l07_e2f import rb1
from runs.contributions.l10_cdk4 import marked
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RbReturn(Component):
    source = (
        "O15194 RHEA:20629. PMID 15051889 cellular RBSP3-dependent "
        "pRB dephosphorylation, DEPOD CTDSPL S807/S811 assignment. "
        "Condition on a CDK4 cohort bearing one accessible matching "
        "serine. The FOXM1c experiment does not identify that site. "
        "Use effective nuclear reset at the CDK4 unit rate, buffered "
        "water and rapid phosphate exchange."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    restore = cycle(rate=activity * enzyme * substrate,
                    per_cycle=[move(1, substrate, available), form(1, pi)], publish_extent=True)


active = cell.stock(nucleus, "active_ctdspl", U)
parts: tuple[Component, ...] = (
    RbReturn(enzyme=active, substrate=marked, available=rb1, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional competent nuclear cohort."),
    degradation(active, 0.1 / T, source="Match SCP2 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# CTDSPL (UniProt O15194, RHEA:20629) supplies the nucleus pool read by RbReturn.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CTDSPL", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

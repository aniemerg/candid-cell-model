"""Q8NI37 RHEA:47004. PMID 30267671 reports human COQ7
dephosphorylation in vitro and supports a positive role of PPTC7
in CoQ synthesis. Select a singly phosphorylated COQ7 cohort within
late assembly units. Its complete inactivity is a sensitivity limit.
Do not assign an individual residue or an upstream kinase.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_coq4 import late
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class COQ7Recovery(Component):
    source = (
        "Assume one inhibitory phosphate removed per unit and no "
        "rephosphorylation over the pulse. Use dilute kinetics with "
        "1 T mean recovery at 1 U phosphatase, about half the late "
        "pathway processing time. Buffer water and divalent ions."
    )
    phosphatase: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    recover = cycle(
        rate=activity * phosphatase * inactive,
        per_cycle=[move(1, inactive, active), form(1, pi)], publish_extent=True,
    )


active = cell.stock(matrix, "active_pptc7", U)
inactive = cell.stock(matrix, "late_coq_capacity_phospho_coq7", U)
route = COQ7Recovery(phosphatase=active, inactive=inactive, active=late, pi=phosphate)
# PPTC7 (UniProt Q8NI37, RHEA:47004) supplies the matrix pool read by COQ7Recovery.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Assume one available site per mature
# chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "PPTC7", active, 0.1 * U / T,
    source='Maintain unit imported phosphatase.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow late CoQ capacity mean lifetime."),
)
# Replace part of initial late with inactive and compare COQ7 DMQ
# capture. Each recovered unit releases one phosphate. Include occupied
# units and l10_coq4 supply and loss in the capacity balance.
start: dict[Stock, Quantity] = {active: 1 * U, inactive: 0 * U}
start.update(expression_birth.start)

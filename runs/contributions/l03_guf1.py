"""Q8N442 RHEA:19669. UniProt GUF1 fidelity and back-translocation
annotations are by inference. Select an optional misplaced 55S
tracer still carrying both the terminal Arg peptidyl-tRNA and
deacylated tRNA. Test one-step return to the GFM1 input. Do not
reverse productive translocation after E-site departure.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_gfm1 import before, gtp, gdp, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Retry(Component):
    source = (
        "Assume GTP-dependent association and hydrolysis on release, "
        "one nucleotide per reset. Use GFM2 unit-input 1 T encounter "
        "and 1 T residence. Buffer protons and water. No estimate of "
        "error incidence or human recovery probability."
    )
    factor: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * blocked * factor * gtp,
                 per_cycle=[move(1, blocked, held), spend(1, factor), spend(1, gtp)])
    reset = cycle(rate=release * held,
                  per_cycle=[move(1, held, ready), form(1, factor), form(1, gdp), form(1, pi)],
                  publish_extent=True)


active = cell.stock(matrix, "available_guf1", U)
blocked = cell.stock(matrix, "mispositioned_55s_terminal_arg", U)
held = cell.stock(matrix, "guf1_gtp_55s_terminal_arg", U)
route = Retry(factor=active, blocked=blocked, held=held, ready=before, gtp=gtp, gdp=gdp, pi=phosphate)
# Mathieson PMID 29449567 Data 2 row 5879 mean of 71.326 and
# 66.072 h for human hepatocytes, l03_acsf2 10 min/T mapping.
loss = 0.693147 / (68.699 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("guf1_access"),
    synthesis(active, loss * (1 * U), source="Balance unit free GUF1."),
    degradation(active, loss, source="Borrow hepatocyte turnover for free factor."),
)
# Replace part of before with blocked. The initial blocked cohort
# equals blocked plus held plus resets. GFM1 pays separately on retry.
start: dict[Stock, Quantity] = {active: 1 * U, blocked: 0 * U, held: 0 * U}


# GUF1 (UniProt Q8N442, RHEA:19669) supplies the matrix pool read by Retry.
# Import the chain before a separate matrix maturation step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GUF1", active, route="matrix_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

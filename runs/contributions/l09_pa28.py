"""R-HSA-9908686, PMID 33531497. Select 3 PSME1 and 4 PSME2
based on the tightly engaged form in Zhao et al., Structural insights
into the human PA28-20S proteasome (endogenous HEK cryo-EM).
Alternative stoichiometry unresolved. Follow first-cap competition
only, excluding hybrids. Do not count PA28-bound cores as 19S
capacity for processing ubiquitylated protein clients.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_psmg3 import core
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pa28Assembly(Component):
    source = (
        "Finite assembly pulse with productive heptamer formation "
        "limited by the scarcer subunit set. Approximate by half "
        "the harmonic mean to avoid seven-body mass action. Borrow "
        "1 T assembly and 19S docking scale with 2 T cap residence."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    uncapped: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    floor = parameter(0.001 * U, within=(0.0001, 1))
    build = cycle(rate=assembly * alpha * beta / (4 * alpha + 3 * beta + floor),
                  per_cycle=[spend(3, alpha), spend(4, beta), form(1, cap)])
    bind = cycle(rate=docking * cap * uncapped,
                 per_cycle=[spend(1, cap), move(1, uncapped, occupied)])
    release = cycle(rate=off * occupied,
                    per_cycle=[form(1, cap), move(1, occupied, uncapped)])


alpha, beta, cap, occupied = (
    cell.stock(cytosol, name, U) for name in
    ("free_psme1", "free_psme2", "pa28_3alpha_4beta", "pa28_ab_20s")
)
parts: tuple[Component, ...] = (
    Pa28Assembly(alpha=alpha, beta=beta, cap=cap, uncapped=core, occupied=occupied),
    Access(pool=core).named("uncapped_20s_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, beta, cap, occupied)}

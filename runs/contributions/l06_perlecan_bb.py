"""R-HSA-2396337. Select extracellular PDGF-BB from the ligand
alternatives. Vary mature BB against fixed intact perlecan, compare
core available to BMP1 and receptor capture from each pool. Count
two B chains per held perlecan and per resulting receptor dimer.
Assume accessible free-core cohort only during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pdgfrb import receptor as beta, dimer as beta_pair, routes
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l06_pdgfbb import available as alpha, receptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixPresentation(Component):
    source = (
        "PMID 9692901, PDGF-BB binding to perlecan domain III-2 "
        "Kd 8 nM without interference at alpha or beta receptors. "
        "Assume one high-affinity site, 8 nM/U locally and equal "
        "1 T binding and release at unit input. Borrow free ligand "
        "receptor capture rates with prompt perlecan return. Exclude "
        "lower-affinity sites and simultaneous matrix contacts."
    )
    core: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    aa: Stock = reads_amount(U)
    bb: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    store = cycle(rate=bind * core * ligand,
                  per_cycle=[move(1, core, held), spend(1, ligand)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, core), form(1, ligand)])
    to_alpha = cycle(rate=capture * held * alpha * alpha,
                     per_cycle=[move(1, held, core), spend(2, alpha), form(1, aa)], publish_extent=True)
    to_beta = cycle(rate=capture * held * beta * beta,
                    per_cycle=[move(1, held, core), spend(2, beta), form(1, bb)], publish_extent=True)


held = cell.stock(cytosol, "matrix_perlecan_pdgfbb", U)
parts: tuple[Component, ...] = (
    MatrixPresentation(core=perlecan, ligand=routes["bb"][-1], held=held, alpha=alpha,
                       beta=beta, aa=receptor.unmarked, bb=beta_pair),
    Access(pool=held).named("perlecan_pdgfbb_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

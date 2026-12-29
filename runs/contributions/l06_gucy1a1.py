"""Incremental soluble cyclase assembly over the l10_cyclase baseline.
Use a closed extra subunit pulse. Vary alpha at matched heme-beta1 and
NOS1 input. Follow cytoglobin nitrate production and cyclase competition
with eIF2 for GTP. Compare increments above the preactivated background.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cygb import nitric_oxide
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import sgc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleCyclaseAssembly(Component):
    source = (
        "Q02108 CPX-928, PMID 15751985 alpha1/beta1 catalytic domain "
        "assembly and heme regulation. Assume one ferrous heme on beta, "
        "one NO captured per activated heterodimer, negligible basal "
        "activity of this additional cohort. Assume 1 T unit encounters "
        "and 2 T unliganded residence. Keep NO bound until existing "
        "active complex retirement over this pulse. l10_cyclase owns "
        "RHEA:13665 turnover, basal supply and active loss."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U*T), nonnegative=True)
    assemble = cycle(rate=bind * alpha * beta, per_cycle=[move(1, alpha, resting), spend(1, beta)])
    dissociate = cycle(rate=off * resting, per_cycle=[move(1, resting, alpha), form(1, beta)])
    activate = cycle(rate=capture * resting * ligand,
                     per_cycle=[move(1, resting, activated), spend(1, ligand)], publish_extent=True)


alpha, beta, resting = (cell.stock(cytosol, name, U) for name in
                        ("free_gucy1a1", "ferrous_heme_gucy1b1", "unliganded_sgc_a1b1"))
parts: tuple[Component, ...] = (
    Access(pool=nitric_oxide).named("nitric_oxide_access"),
    Access(pool=resting).named("resting_sgc_a1b1_access"),
    SolubleCyclaseAssembly(alpha=alpha, beta=beta, resting=resting, ligand=nitric_oxide, activated=sgc),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, beta, resting)}

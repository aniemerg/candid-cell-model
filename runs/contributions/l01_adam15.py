"""R-HSA-4224014. Compare p120 capture and PS1-dependent catenin
release at fixed ADAM10 with an optional active surface ADAM15 cohort.
Keep CTNNB1 on the membrane stub until the existing secretase step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ank3 import pair
from runs.contributions.l12_cdh1_cleavage import shed, stub
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AlternativeCadherinShedding(Component):
    source = (
        "PMID 18434311, human breast cell line evidence for ADAM15 "
        "ectodomain shedding. Transfer substrate specificity only. "
        "Normal epithelial contribution unknown, disabled by default. "
        "Assume functionally equivalent residual tails for PS1 processing "
        "(PMID 11953314), without assuming identical cleavage position. "
        "Borrow ADAM10 effective activity, water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ectodomain: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=activity * enzyme * substrate,
                 per_cycle=[spend(1, substrate), form(1, ectodomain), form(1, retained)],
                 publish_extent=True)


active = cell.stock(cytosol, "surface_adam15", U)
parts: tuple[Component, ...] = (
    AlternativeCadherinShedding(enzyme=active, substrate=pair, ectodomain=shed, retained=stub),
    synthesis(active, 0 * U / T, source="No sustained delivery assumed for optional pulse."),
    degradation(active, 0.05 / T, source="Borrow surface ADAM10 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

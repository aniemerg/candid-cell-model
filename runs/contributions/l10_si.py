"""Optional brush-border sucrose pulse.

With matched external sucrose and SI vary SGLT1 glucose clearance
and follow fructose available to GLUT5.
Each extent adds one glucose and one fructose before transport. Count
two hexose equivalents per remaining sucrose. In this comparison both
outside stocks represent the same lumen with GLUT4 background held fixed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_trarg1 import outside as glucose
from runs.contributions.l11_glut5 import outside as fructose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sucrase(Component):
    source = (
        "R03 P14410 GO:0004575. Human SI UniProt Q1JQ80 kinetics "
        "reports sucrose Km 10.37 mM. Use l11_glut5 scale 1 mM per U "
        "and borrow turnover 1/T. Resolve the sucrase site of the mature "
        "associated pair only. Assume water excess. PMC5491789 human "
        "SI mixed product inhibition at 0.7 mM glucose lowers catalytic "
        "efficiency by about 20%. Infer apparent competitive Ki 2.8 mM "
        "from 1/(1+0.7/Ki)=0.8. Assume weaker complex binding at 7 mM "
        "to allow a modest Vmax decrease. Treat luminal sugar as locally "
        "well mixed. No fructose inhibition assigned."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    aldose: Stock = reads_amount(U)
    ketose: Stock = reads_amount(U)
    km = parameter(10.37 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    free_ki = parameter(2.8 * U, within=(0.001, 1000))
    bound_ki = parameter(7 * U, within=(0.001, 1000))
    _denominator = km * (1 + aldose / free_ki) + sugar * (1 + aldose / bound_ki)
    hydrolyze = cycle(rate=turnover * enzyme * sugar / _denominator,
                      per_cycle=[spend(1, sugar), form(1, aldose), form(1, ketose)],
                      publish_extent=True)


surface = cell.stock(cytosol, "brush_border_active_si", U)
sucrose = cell.stock(cytosol, "sucrose_outside", U)
sucrase = Sucrase(enzyme=surface, sugar=sucrose, aldose=glucose, ketose=fructose)
parts: tuple[Component, ...] = (
    sucrase,
    synthesis(surface, 0 * U / T, source="Optional epithelial cohort with no replacement during pulse."),
    degradation(surface, 0.1 / T, source="Assume 10 T mean surface lifetime, including shedding."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, sucrose: 0 * U}

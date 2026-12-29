"""Optional brush-border sucrose pulse.

With matched external sucrose and SGLT1/GLUT5 inputs vary surface SI.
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
        "associated pair only. Assume water excess and dilute products "
        "so that glucose inhibition is negligible during initial uptake."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    aldose: Stock = reads_amount(U)
    ketose: Stock = reads_amount(U)
    km = parameter(10.37 * U, within=(0.001 * U, 1000 * U))
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * sugar / (km + sugar),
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

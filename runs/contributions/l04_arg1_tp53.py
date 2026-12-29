"""R-HSA-9959857, doi:10.1038/s41586-019-0996-7. Transfer
the sign of human cell-line p53 regulation to an ARG1-positive
cohort. Assume one competent p53 set per regulatory site.
Use occupancy to scale existing lumped ARG1 synthesis, with
fast transcript equilibration. No additional synthesis or loss.

Compare at fixed arginine input with and without competent p53.
Count bound in site and p53 totals. Follow free arginine, urea
and charged tRNA through the existing RARS1 competition.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l06_arg1 as arg, l07_jup as sf
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class ArgRepression(Component):
    source = "Assume half of basal supply sensitive at full occupancy of 0.001 U SFN-scale sites."
    occupied: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    strength = parameter(1000 / U, nonnegative=True)
    reduce = control(target=supply, replace=supply.baseline / (1 + strength * occupied))


vacant = cell.stock(nucleus, "arg1_vacant", U)
bound = cell.stock(nucleus, "arg1_tp53", U)
supply = next(p for p in arg.parts if isinstance(p, Synthesis) and p.protein.key == arg.arg1.key)
parts: tuple[Component, ...] = (
    sf.SFNBinding(free=sf.p53, vacant=vacant, bound=bound,
                  opened=ac.opened, closed=ac.closed).named("arg1_p53_binding"),
    ArgRepression(occupied=bound, supply=supply.produce),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U}

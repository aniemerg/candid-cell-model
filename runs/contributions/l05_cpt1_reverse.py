"""Human-GEM 2.2.0 MAR02626, RHEA:12661. Reverse gross CPT1
transfer at the cytosolic face competes with CACT import. Retain
the shared ACC2-sensitive free cohort with existing CPT1A expression.
Mirror l03_bbox1 load at default nonmuscle settings, assuming unit
equilibrium ratio in U and dilute substrates. No inference of tissue
net direction or muscle-specific saturation in reverse. Each event
moves one palmitoyl group and preserves total carnitine and total CoA.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l03_bbox1 import cpt1, ester_c, carnitine, cyt_coa, acyl_c
from runs.contributions.l09_turnover import Access


class CptOneReturn(Component):
    source = __doc__
    cpt1: Stock = reads_amount(U)
    ester_c: Stock = reads_amount(U)
    cyt_coa: Stock = reads_amount(U)
    carnitine: Stock = reads_amount(U)
    acyl_c: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    unload = cycle(
        rate=transfer * cpt1 * ester_c * cyt_coa,
        per_cycle=[spend(1, ester_c), spend(1, cyt_coa), form(1, carnitine), form(1, acyl_c)],
        publish_extent=True,
    )



reaction = CptOneReturn(
    cpt1=cpt1,
    ester_c=ester_c,
    cyt_coa=cyt_coa,
    carnitine=carnitine,
    acyl_c=acyl_c,
)
parts: tuple[Component, ...] = (reaction, Access(pool=ester_c).named("outer_palmitoylcarnitine_access"),)
start: dict[Stock, Quantity] = {

}

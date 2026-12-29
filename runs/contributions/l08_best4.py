"""BEST4 Q8NFU0. PMID 18400985, HEK cell reversal potentials,
reports HCO3/Cl permeability in the range 0.6-0.7 for a group
including hBest4. Take 0.65 as an estimate. Compare NBCn1 uptake
and AE3 reversal during identical calcium pulses with fixed initial
chloride but different base loads. No fixed coupling. Track each
anion in both pools and include other sources and sinks separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_slc4a7 import outside
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BestFour(Component):
    source = (
        "Borrow BEST1 rapid Ca gating at 1 U midpoint and "
        "Cl permeability 0.2/(U T). Assume equal volumes and "
        "zero voltage. Neglect ion competition and Ca depletion."
    )
    pores: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    relative = parameter(0.65, nonnegative=True)
    _fourth = ca * ca * ca * ca
    _rate = permeability * pores * _fourth / (_fourth + 1 * U * U * U * U)
    cl_in = flow(source=co, target=ci, rate=_rate * downhill.of(co, ci), publish_total=True)
    cl_out = flow(source=ci, target=co, rate=_rate * downhill.of(ci, co), publish_total=True)
    base_in = flow(source=bo, target=bi, rate=relative * _rate * downhill.of(bo, bi), publish_total=True)
    base_out = flow(source=bi, target=bo, rate=relative * _rate * downhill.of(bi, bo), publish_total=True)


pores = cell.stock(cytosol, "surface_best4_pentamers", U)
route = BestFour(pores=pores, ca=calcium, ci=chloride_in, co=chloride_out, bi=bicarbonate, bo=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(pores, 0 * U / T, source="Optional epithelial channel delivery."),
    degradation(pores, 0.1 / T, source="Borrow NBCn1 surface lifetime 10 T."),
)
start: dict[Stock, Quantity] = {pores: 0 * U}

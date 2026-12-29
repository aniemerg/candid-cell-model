"""BEST3 Q8N1M1. doi:10.1038/s41467-026-80352-8 reports
glutaminase-dependent opening and enhanced glutamate permeability.
Restrict to preassociated surface BEST3-GLS2 units in a short pulse.
GLS2 stoichiometry and delivery to the surface remain unresolved.
Matrix GLS2 cannot bind across compartments. Do not count matrix
sites again or assume local glutamine hydrolysis.

Compare EAAT2 retrieval and chloride redistribution at fixed cytosolic
glutamate as Ca rises. Track each anion across both sides including
other sinks. These are parallel permeation events with no fixed ratio.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l11_eaat2 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BestThree(Component):
    source = (
        "Borrow BEST1 rapid calcium occupancy, 1 U midpoint, Hill "
        "power four and 0.2/(U T) open Cl permeability. Use 10% of "
        "that for glutamate as a placeholder. Assume dilute solutes "
        "at zero voltage and equal volumes. Omit GABA modulation."
    )
    pores: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    relative = parameter(0.1, nonnegative=True)
    _fourth = ca * ca * ca * ca
    _rate = permeability * pores * _fourth / (_fourth + 1 * U * U * U * U)
    cl_in = flow(source=co, target=ci, rate=_rate * downhill.of(co, ci), publish_total=True)
    cl_out = flow(source=ci, target=co, rate=_rate * downhill.of(ci, co), publish_total=True)
    glu_in = flow(source=go, target=gi, rate=relative * _rate * downhill.of(go, gi), publish_total=True)
    glu_out = flow(source=gi, target=go, rate=relative * _rate * downhill.of(gi, go), publish_total=True)


pores = cell.stock(cytosol, "surface_best3_gls2_pores", U)
route = BestThree(pores=pores, ca=calcium, ci=chloride_in, co=chloride_out, gi=glutamate, go=outside)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {pores: 0 * U}

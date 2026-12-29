"""MAR09031, SLC22A7. PMID 21446918 human OAT2 in HEK293
supports orotate uptake by glutamate exchange. The reported
46 µL/min/mg clearance gives neither turnover per site nor Km.
Restrict to coupled flux with 1:1 reversal from the reconstruction.
No separate glutamate efflux assigned here.

For the hepatic pulse interpret the bath as sinusoidal and leave
the apical URAT1 cohort absent. Compare UMPS conversion at matched
CAD supply and varying cytosolic glutamate. Each net entry delivers
one orotate and adds one glutamate to the bath.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_eaat2 import glutamate, outside
from runs.contributions.l11_urat1 import orotate, orotate_o
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OatExchange(Component):
    source = (
        "Assume equal volumes and symmetric independent binding. "
        "Choose 1 U midpoints for both solutes (100 µM per orotate U "
        "as in URAT1) and 1/T exchange per site. No URAT1 affinity transfer."
    )
    active: Stock = reads_amount(U)
    oi: Stock = reads_amount(U)
    oo: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _scale = turnover * active / (half + oi + gi) / (half + oo + go)
    uptake = cycle(rate=_scale * oo * gi, per_cycle=[move(1, oo, oi), move(1, gi, go)],
                   publish_extent=True)
    release = cycle(rate=_scale * oi * go, per_cycle=[move(1, oi, oo), move(1, go, gi)],
                    publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc22a7", U)
route = OatExchange(active=carrier, oi=orotate, oo=orotate_o, gi=glutamate, go=outside)
parts: tuple[Component, ...] = (
    route,
    Access(pool=orotate).named("cytosolic_orotate_access"),
    Access(pool=orotate_o).named("external_orotate_access"),
    synthesis(carrier, 0 * U / T, source="Optional mature hepatic OAT2 pulse."),
    degradation(carrier, 0.1 / T, source="Borrow illustrative OCT1 surface lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}

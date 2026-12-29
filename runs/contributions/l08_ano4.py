"""ANO4 Q32M45 RHEA:38663. Transfer Ca-dependent scrambling
from TMEM16D in the mouse cell study PMID 23532839. Restrict to
PC and PS at the plasma membrane. No assumption of chloride passage
or obligatory countertransport. Vary PC load during a calcium pulse
and follow PS supply to ATP11A and PC supply to ATP10A. Count each
lipid separately across both leaflets including other trafficking.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_atp8b2 import inner, outer
from runs.contributions.l05_orp6 import pm_ps
from runs.contributions.l11_atp11a import outer_ps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Tmem16d(Component):
    source = (
        "Assume equal leaflet areas and a common saturable transport "
        "path with equal 1 U affinity scales. Borrow ANO3 low-load "
        "slope 1/(U T) and 1 U cytosolic calcium midpoint. The "
        "competition strength is unknown. No calcium depletion."
    )
    enzyme: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    pc_i: Stock = reads_amount(U)
    pc_o: Stock = reads_amount(U)
    ps_i: Stock = reads_amount(U)
    ps_o: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _capacity = turnover * enzyme * ca / (1 * U + ca)
    _scale = _capacity / (half + pc_i + pc_o + ps_i + ps_o)
    expose_pc = flow(source=pc_i, target=pc_o, rate=_scale * pc_i, publish_total=True)
    restore_pc = flow(source=pc_o, target=pc_i, rate=_scale * pc_o, publish_total=True)
    expose_ps = flow(source=ps_i, target=ps_o, rate=_scale * ps_i, publish_total=True)
    restore_ps = flow(source=ps_o, target=ps_i, rate=_scale * ps_o, publish_total=True)


active = cell.stock(cytosol, "surface_ano4", U)
route = Tmem16d(enzyme=active, ca=calcium, pc_i=inner, pc_o=outer, ps_i=pm_ps, ps_o=outer_ps)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional surface delivery."),
    degradation(active, 0.1 / T, source="Borrow ANO3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

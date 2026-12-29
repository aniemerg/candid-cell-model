"""Constitutive RPE in parallel with the optional RPEL1 hypothesis.

Q96AT9 RHEA:13677. PMID 20923965 supports both ligand forms and
metal-bound human enzyme. Do not assign a unique physiological metal.
Oxidative input can reach xylulose 5-P, and XYLB input can reach
RPIA and PRPS1 in reverse. Both directions preserve total pentoses
and neither costs NADPH.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_rpel1 import xylulose
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pgls import ribulose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PentoseEpimerization(Component):
    source = (
        "Keep the RPEL1 stationary Xu5P/Ru5P ratio 1.48 (animal liver "
        "proxy PMID 3826613). Assume common saturation at 1 U total "
        "pentose and 1/T forward turnover, matching dilute RPEL1. "
        "Request net conversion to avoid opposing gross demands."
    )
    active: Stock = reads_amount(U)
    ru: Stock = reads_amount(U)
    xu: Stock = reads_amount(U)
    ratio = parameter(1.48, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * active / (1 * U + ru + xu)
    forward = flow(source=ru, target=xu, rate=_scale * downhill.of(ru, xu / ratio), publish_total=True)
    reverse = flow(source=xu, target=ru, rate=_scale * downhill.of(xu / ratio, ru), publish_total=True)


active = cell.stock(cytosol, "metal_loaded_rpe", U)
parts: tuple[Component, ...] = (
    PentoseEpimerization(active=active, ru=ribulose, xu=xylulose),
    Access(pool=xylulose).named("xylulose_5p_access"),
    synthesis(active, 0.1 * U / T, source="Borrow balanced RPIA maturation."),
    degradation(active, 0.1 / T, source="Borrow RPIA mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}

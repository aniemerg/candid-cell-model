"""Conditional HYI activity and cofactor demand of GRHPR.

UniProtKB Q5T013 (by similarity), R03 GO:0008903 IEA/IBA and RHEA:11952.
Cytosolic access and human activity are hypotheses. Leave active supply
off unless explicitly supplied. In a hydroxypyruvate pulse compare GRHPR
extents with and without HYI and count both isomers plus D-glycerate.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l06_grhpr import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrioseIsomerization(Component):
    source = (
        "Use reversible uni-uni kinetics with common saturation by either "
        "isomer. Assume equal affinity and unit equilibrium ratio for lack "
        "of measured values. At low substrate choose the same slope per "
        "active U as GRHPR at saturating cofactor. Share the substrate "
        "with both redox routes at twice that reference clearance."
    )
    active: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(keto, capacity=limit * keto, grant=proportional)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = turnover * active / (half + keto + aldehyde)
    forward = flow(source=keto, target=aldehyde, rate=_rate * keto, publish_total=True)
    reverse = flow(source=aldehyde, target=keto, rate=_rate * aldehyde, publish_total=True)


active = cell.stock(cytosol, "active_hyi", U)
product = cell.stock(cytosol, "tartronate_semialdehyde", U)
exchange = TrioseIsomerization(active=active, keto=substrate, aldehyde=product)
parts: tuple[Component, ...] = (
    exchange,
    synthesis(active, 0 * U / T, source="Conditional active HYI input, human flux unknown."),
    degradation(active, 0.05 / T, source="Assume GRHPR replacement timescale."),
)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}

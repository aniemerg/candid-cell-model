"""Q16790 RHEA:10748. PMID 18703501 measured soluble human
CA IX domains with and without the proteoglycan region. Use the
reported 7.5 mM CO2 midpoint as a proxy for an outward-facing
zinc-loaded site on a gastric epithelial cell. Keep the 6.9 mM
estimate (PMID 11676494) separate. Assume 1 mM/U bath and borrow
CA IV dilute activity, bicarbonate inhibition and the common
buffered 20:1 bicarbonate/gas equilibrium. Water and pH fixed.

At fixed CA IV compare NBCn1 substrate uptake for different CA IX
surface abundance. Each hydration transfers one carbon, including
both bath and cellular pools when comparing net exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l11_ca4 import gas, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceCaNine(Component):
    source = __doc__
    sites: Stock = reads_amount(U)
    dissolved: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    half = parameter(7.5 * U, within=(0.001, 1000))
    slope = parameter(1 / (U * T), nonnegative=True)
    _available = slope * sites / (1 + dissolved / half + base / (26 * U))
    hydration = flow(source=dissolved, target=base, rate=_available * dissolved, publish_total=True)
    reversal = flow(source=base, target=dissolved, rate=_available * base / 20, publish_total=True)


active = cell.stock(cytosol, "surface_holo_ca9", U)
parts: tuple[Component, ...] = (
    SurfaceCaNine(sites=active, dissolved=gas, base=outside),
    synthesis(active, 0 * U / T, source="Optional CA IX delivery to the surface."),
    degradation(active, 0.1 / T, source="Borrow CA XII residence of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

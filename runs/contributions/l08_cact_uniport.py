"""Human-GEM MAR02590, O43772. PMID 1932043 rat liver carrier
in proteoliposomes gave carnitine uptake and efflux, external K0.5
0.53 mM and about tenfold lower maximal uniport than exchange at
25 C. Transfer this ratio and symmetric 0.53 U scale at 1 mM/U
to the existing human carrier. Do not infer a human Vmax.

Start with low matrix carnitine and compare C16 ester entry after
cytosolic BBOX1 production. Sum free and esterified carnitine across
both sides. Uniport alone transfers no acyl group or counter-ion.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_bbox1 import carrier, carnitine, inner
from runs.contributions.l08_glut1 import downhill


class CarnitineLeak(Component):
    source = (
        "Use one exchange/T at unit substrates in l03_bbox1 as "
        "reference for 0.1/T maximal uniport. Equal reference volumes "
        "and negligible acyl occupancy during the loading interval."
    )
    active: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    half = parameter(0.53 * U, within=(0.001, 1000))
    _rate = turnover * active / (half + cyt + matrix)
    entry = flow(source=cyt, target=matrix, rate=_rate * downhill.of(cyt, matrix), publish_total=True)
    exit_c = flow(source=matrix, target=cyt, rate=_rate * downhill.of(matrix, cyt), publish_total=True)


route = CarnitineLeak(active=carrier, cyt=carnitine, matrix=inner)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}

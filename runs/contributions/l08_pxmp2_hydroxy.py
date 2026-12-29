"""MAR04469. PMID 19352492 motivates partial PXMP2 dependence as
in l08_pxmp2. Assume unresolved diffusion accounts for half the
AGXT export scale, symmetric access and zero electrical potential.
At the reference 1 U of pore, net export is zero for equal pools.

Vary pore at matched local serine transamination. Compare GRHPR
and HYI supply. Subtract inward return from existing deliver total
for net C3 transfer. No parallel outward route.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, flow, parameter, reads_amount, reads_flow,
)
from runs.contributions.l08_pxmp2 import pore
from runs.contributions.l10_agxt_serine import hydroxy, route as agxt, substrate


class HydroxyPassage(Component):
    source = "Scale existing export and match reverse to its default 0.5/T at 1 U pore."
    channel: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    release: Flow = reads_flow(U / T)
    exchange = parameter(0.5 / T, nonnegative=True)
    _fraction = 0.5 + channel / (2 * U)
    modify = control(target=release, replace=release.baseline * _fraction)
    back = flow(source=bulk, target=local, rate=exchange * bulk * _fraction, publish_total=True)


parts: tuple[Component, ...] = (
    HydroxyPassage(channel=pore, local=hydroxy, bulk=substrate, release=agxt.deliver),
)
start: dict[Stock, Quantity] = {}

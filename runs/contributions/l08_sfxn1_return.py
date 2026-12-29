"""Human-GEM MAR05113. SFXN1 alanine uptake already belongs to
l03_pus1_ser. Include reversible access from matrix alanine produced
by GPT2 and AGXT2. PMID 30442778 affinities and 1 mM/U convention
as in that route. Reverse symmetry follows the model, not the assay.

Vary matrix alanine at fixed cytosolic serine and compare AARS1 and
AARS2 substrate. Each net return transfers one free alanine. Keep
serine priority, leaving (1+a)/(1+a+s) of carrier capacity for both
alanine directions together. No new protein supply or loss.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, flow, reads_amount, reads_flow
from runs.contributions.l03_pus1_ser import ala, alanine, cytosolic, entry, sfxn1, transport


class AlanineReturn(Component):
    source = (
        "Assume equal effective volumes and symmetric 0.371 U alanine "
        "occupancy. Share 1/T turnover with the existing forward flows. "
        "At zero matrix alanine the previous import request is unchanged."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    ser: Stock = reads_amount(U)
    uptake: Flow = reads_flow(U / T)
    _a = cyt / (0.371 * U)
    _m = matrix / (0.371 * U)
    _s = ser / (0.170 * U)
    _factor = (1 + _a) / (1 + _a + _m)
    partition = control(target=uptake, replace=uptake.baseline * _factor)
    release = flow(source=matrix, target=cyt,
                   rate=entry.capacity * carrier * _m * _factor / (1 + _a + _s),
                   publish_total=True)


route = AlanineReturn(carrier=sfxn1, cyt=alanine, matrix=ala, ser=cytosolic, uptake=transport.transport)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}

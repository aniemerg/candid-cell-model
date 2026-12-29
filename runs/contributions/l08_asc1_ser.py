"""Human-GEM 2.2.0 MAR05460. Select SLC7A10:SLC3A2.
PMID 10863037 supports human Asc-1 transport and PMID 25755256
links Asc-1 to serine and glycine metabolism in mouse brain.
Use only L-serine and glycine, one for one without Na movement.
Compare SHMT1 supply and GlyT2 uptake as extracellular L-serine
varies at fixed internal glycine. Count each species across both
sides before interconversion or other transport.

Reserve the nominal glycine/alanine occupancy of l11_asc1 first.
Apply the same remainder to both orientations here. This kinetic
priority is illustrative. Use its heterodimer supply and loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_asct1 import serine, outside as ser_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_asc1 import carrier, glycine, outside, alanine, outside_ala


class AscSerine(Component):
    source = (
        "Match Asc-1 1 U glycine and 0.458 U alanine scales. Assume "
        "equal volumes, unit limiting turnover per T and 0.077 U "
        "L-serine scale from ASCT1 for comparison, without assigning "
        "D-serine affinity. Share external serine at 2/T."
    )
    active: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.077 * U, within=(0.001, 1000))
    _gi = gi / (1 * U)
    _go = go / (1 * U)
    _ai = ai / (0.458 * U)
    _ao = ao / (0.458 * U)
    _used = (_gi * _ao + _go * _ai) / (1 + _gi + _ai) / (1 + _go + _ao)
    _scale = turnover * active * (1 - _used) / (1 + _gi + si / half) / (1 + _go + so / half)
    import_ser = cycle(rate=_scale * _gi * so / half,
                       per_cycle=[move(1, gi, go), move(1, so, si)], publish_extent=True)
    export_ser = cycle(rate=_scale * _go * si / half,
                       per_cycle=[move(1, go, gi), move(1, si, so)], publish_extent=True)


route = AscSerine(active=carrier, gi=glycine, go=outside, ai=alanine, ao=outside_ala, si=serine, so=ser_out)
parts: tuple[Component, ...] = (route, Access(pool=ser_out).named("outside_serine_access"))
start: dict[Stock, Quantity] = {}

"""Human-GEM MAR06299, MAR06300, MAR06303 and MAR06309. PMID 12807890 reconstituted human
SLC25A2 supports transport of both basic amino acids. Choose the
electroneutral cation pair, omitting the proposed extra proton.
Unlike ornithine/citrulline exchange neither substrate is neutral.
Use the existing ORC2 carrier and distinguish it from SLC25A29.

At equal lysine supply compare RARS2 charging and AASS demand with
different ornithine loads. Each arginine entering costs a matrix
lysine and supplies cytosolic KARS1. Histidine competes with arginine
and feeds HARS2. Follow MAR06303 by assuming neutral histidine plus
one inward proton equivalent per lysine or arginine released. The proton coupling
is a model choice. Bulk matrix protons are buffered.
"""
from cellmodel import spend, Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_orc2 import active, outside, lysine, lys_c
from runs.contributions.l03_rars2 import arginine as arg_m
from runs.contributions.l03_hars2 import his as his_m
from runs.contributions.l11_carns1 import his
from runs.contributions.l10_respiration import gradient
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_arg1 import arginine as arg_c


class ArginineEntry(Component):
    source = (
        "Borrow ORC2 symmetric scales, 1 mM/U and 1/T turnover. "
        "Use the remaining outer fraction after 0.4 mM ornithine "
        "occupancy and the same 0.32 mM lysine dependence. Assume "
        "0.4 mM arginine midpoint by analogy to ornithine. Keep "
        "these rates aligned with l03_orc2 when rescaling."
    )
    carrier: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    ac: Stock = reads_amount(U)
    am: Stock = reads_amount(U)
    lc: Stock = reads_amount(U)
    lm: Stock = reads_amount(U)
    hc: Stock = reads_amount(U)
    hm: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    # Assume the same effective histidine midpoint and saturating
    # proton permission at 1 U of the common gradient.
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.4 * U, within=(0.001, 1000))
    _available = carrier * (0.4 * U) / (0.4 * U + orn)
    # Mutually exclusive binding to each face. Retain the lysine
    # affinity relative to 0.4 U arginine and histidine.
    _lys = half / (0.32 * U)
    _outer = half + ac + hc + _lys * lc
    _inner = half + am + _lys * lm
    _base = turnover * _available / _outer / _inner
    _rate = _base * _lys
    return_arg = cycle(rate=_base * hc * am * drive / (1 * U + drive),
                       per_cycle=[move(1, hc, hm), move(1, am, ac), spend(1, drive)],
                       publish_extent=True)
    histidine_in = cycle(rate=_rate * hc * lm * drive / (1 * U + drive),
                         per_cycle=[move(1, hc, hm), move(1, lm, lc), spend(1, drive)],
                         publish_extent=True)
    reverse = cycle(rate=_rate * am * lc, per_cycle=[move(1, am, ac), move(1, lc, lm)],
                    publish_extent=True)
    exchange = cycle(rate=_rate * ac * lm,
                     per_cycle=[move(1, ac, am), move(1, lm, lc)], publish_extent=True)


route = ArginineEntry(carrier=active, orn=outside, ac=arg_c, am=arg_m, lc=lys_c, lm=lysine,
                      hc=his, hm=his_m, drive=gradient)
parts: tuple[Component, ...] = (route, Access(pool=arg_m).named("matrix_free_arg_access"))
start: dict[Stock, Quantity] = {}

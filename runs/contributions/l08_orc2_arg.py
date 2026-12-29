"""Human-GEM MAR06299 and MAR06300. PMID 12807890 reconstituted human
SLC25A2 supports transport of both basic amino acids. Choose the
electroneutral cation pair, omitting the proposed extra proton.
Unlike ornithine/citrulline exchange neither substrate is neutral.
Use the existing ORC2 carrier and distinguish it from SLC25A29.

At equal lysine supply compare RARS2 charging and AASS demand with
different ornithine loads. Each net arginine entering costs a matrix
lysine and supplies cytosolic KARS1. Track both amino acids across
the two sides before other uses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_orc2 import active, outside, lysine, lys_c
from runs.contributions.l03_rars2 import arginine as arg_m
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
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.4 * U, within=(0.001, 1000))
    _available = carrier * (0.4 * U) / (0.4 * U + orn)
    _rate = turnover * _available / (half + ac + am) / (0.32 * U + lc + lm)
    reverse = cycle(rate=_rate * am * lc, per_cycle=[move(1, am, ac), move(1, lc, lm)],
                    publish_extent=True)
    exchange = cycle(rate=_rate * ac * lm,
                     per_cycle=[move(1, ac, am), move(1, lm, lc)], publish_extent=True)


route = ArginineEntry(carrier=active, orn=outside, ac=arg_c, am=arg_m, lc=lys_c, lm=lysine)
parts: tuple[Component, ...] = (route, Access(pool=arg_m).named("matrix_free_arg_access"))
start: dict[Stock, Quantity] = {}

"""Human-GEM 2.2.0 MAR02629. Select mitochondrial O43772
(SLC25A20, PMC8066319). l03_bbox1 already imports the ester.
Complete only the reverse reaction using the same carrier produced
through TIMM9 and retired in l03_slc25a20. The supplied hepatocyte
half-lives in hours cannot set a rate in T.

After matrix CPT2 esterification compare free carnitine available to
cytosolic CPT1 and matrix ester remaining for CPT2 at varying external
carnitine. Sum carnitine across free and ester forms on both sides.
Each reverse step returns one C16 ester to the cytosolic face while
delivering one free carnitine to the matrix.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import carrier, carnitine, inner, ester_c, ester_m
from runs.contributions.l09_turnover import Access


class EsterReturn(Component):
    source = (
        "Mirror l03_bbox1 dilute exchange coefficient 1/(U² T), "
        "assuming equal effective volumes and no intrinsic directional "
        "bias. The two requests describe gross opposing exchanges."
    )
    active: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    acyl_c: Stock = reads_amount(U)
    acyl_m: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    reverse = cycle(rate=rate * active * outer * acyl_m,
                    per_cycle=[move(1, outer, matrix), move(1, acyl_m, acyl_c)],
                    publish_extent=True)


route = EsterReturn(active=carrier, outer=carnitine, matrix=inner, acyl_c=ester_c, acyl_m=ester_m)
parts: tuple[Component, ...] = (
    route,
    Access(pool=carnitine).named("cytosolic_carnitine_access"),
    Access(pool=ester_m).named("matrix_palmitoylcarnitine_access"),
)
start: dict[Stock, Quantity] = {}

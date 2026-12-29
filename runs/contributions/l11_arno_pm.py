"""At fixed CYTH2 vary surface ARF6-GTP. Compare COPI retrieval
and CCDC120-dependent delivery. Each docked site retains ARF6-GTP,
each newly activated ARF1 takes a free GTP and releases GDP. End the
comparison before hydrolysis of surface ARF1, separately from Golgi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arap2 import active
from runs.contributions.l11_cyth2 import free, inactive, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceArno(Component):
    source = (
        "Q99418 PMID 17409355 HeLa and COS-7 surface recruitment "
        "of ARNO by ARF6-GTP and activation of ARF1. Assume "
        "permissive PH-domain lipids, common mobile GDP-ARF1 "
        "and mutually exclusive CYTH2 locations. Borrow Golgi "
        "0.5/(U T) capture, 1 T dwell and 1/T unit exchange. "
        "l11_cyth2 owns free GEF supply and loss."
    )
    mobile: Stock = reads_amount(U)
    cue: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * mobile * cue, per_cycle=[move(1, mobile, gef), spend(1, cue)])
    leave = cycle(rate=escape * gef, per_cycle=[move(1, gef, mobile), form(1, cue)])
    switch = cycle(rate=exchange * gef * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(1, donor, released)], publish_extent=True)


docked = cell.stock(cytosol, "surface_cyth2_arf6_gtp", U)
product = cell.stock(cytosol, "surface_arf1_gtp", U)
parts: tuple[Component, ...] = (
    SurfaceArno(mobile=free, cue=active, gef=docked, substrate=inactive, product=product,
                donor=gtp, released=gdp),
)
start: dict[Stock, Quantity] = {docked: 0 * U, product: 0 * U}

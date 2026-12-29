"""MAR20058 RHEA:44105. Separate free C10 aldehyde from the
C16 SGPL1 products. Compare LDH redox input with and without
decanal at fixed ACOT7 activity. One NADH and one free decanoate
per turnover, no CoA release or ester activation here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_abhd3 import myristate
from runs.contributions.l06_acot7_c10 import acid
from runs.contributions.l10_sgpl1 import (
    dehydrogenase, saturated, odd, nad, nadh,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecanalOxidation(Component):
    source = (
        "P51648, PMC4109017 shows chain-length dependence of human FALDH. "
        "MAR20060. Treat C10 and C14 inputs as trace relative to C16/C17. "
        "Borrow C16 apparent 1 U midpoint "
        "and 1/T at unit NAD until measured relative rates are available. "
        "Reuse mature microsomal sites on the cytosolic face. H+ and water buffered."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    c14: Stock = reads_amount(U)
    myristate: Stock = reads_amount(U)
    c16: Stock = reads_amount(U)
    c17: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    _rate = turnover * sites * ox / (1 * U + substrate + c14 + c16 + c17)
    oxidize = cycle(rate=_rate * substrate,
                    per_cycle=[move(1, substrate, product), move(1, ox, red)], publish_extent=True)
    # Vary C14 input at fixed ABHD3 flux. Each myristate produced here
    # reduces one NAD and occupies sites otherwise available to decanal.
    oxidize_c14 = cycle(rate=_rate * c14,
                        per_cycle=[move(1, c14, myristate), move(1, ox, red)], publish_extent=True)


aldehyde = cell.stock(cytosol, "decanal", U)
tetradecanal = cell.stock(cytosol, "tetradecanal", U)
route = DecanalOxidation(sites=dehydrogenase, substrate=aldehyde, product=acid,
                         c14=tetradecanal, myristate=myristate,
                         c16=saturated, c17=odd, ox=nad, red=nadh)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {aldehyde: 0 * U, tetradecanal: 0 * U}

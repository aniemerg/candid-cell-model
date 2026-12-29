"""MAR20058 RHEA:44105. Separate free C10 aldehyde from the
C16 SGPL1 products. Compare LDH redox input with and without
decanal at fixed ACOT7 activity. One NADH and one free decanoate
per turnover, no CoA release or ester activation here.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_acot7_c10 import acid
from runs.contributions.l10_sgpl1 import (
    UnsaturatedAldehydeRecovery, dehydrogenase, saturated, odd, nad, nadh,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecanalOxidation(UnsaturatedAldehydeRecovery):
    source = (
        "P51648, PMC4109017 shows chain-length dependence of human FALDH. "
        "Treat this C10 input as trace. Borrow C16 apparent 1 U midpoint "
        "and 1/T at unit NAD until measured relative rates are available. "
        "Reuse mature microsomal sites on the cytosolic face. H+ and water buffered."
    )


aldehyde = cell.stock(cytosol, "decanal", U)
route = DecanalOxidation(sites=dehydrogenase, substrate=aldehyde, product=acid,
                         c16=saturated, c17=odd, ox=nad, red=nadh)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {aldehyde: 0 * U}

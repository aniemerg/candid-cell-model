"""Human-GEM MAR11740. Select all-cis 7,10,13 C16 from
alpha-linolenate. Compare free CoA release here with continued
shortening which requires additional matrix CoA.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acot2 import StearateRelease, active, coa
from runs.contributions.l03_n3_c16 import c16
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TrieneHydrolysis(StearateRelease):
    source = (
        "Borrow ACOT2 1 U midpoint and 1/T turnover for trace C16:3 "
        "as for C16:2. No measured selectivity or free acid export."
    )


acid = cell.stock(matrix, "cis_7_10_13_hexadecatrienoate", U)
parts: tuple[Component, ...] = (
    TrieneHydrolysis(enzyme=active, ester=c16, acid=acid, free=coa),
    Access(pool=c16).named("matrix_n3_c16_access"),
)
# A C16 chain entering through DECR1 at trans-2 bypasses this branch.
start: dict[Stock, Quantity] = {acid: 0 * U}

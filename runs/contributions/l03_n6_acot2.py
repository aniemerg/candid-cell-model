"""MAR11736 has conflicting substrate and product geometry.
Select 7Z,10Z on both sides, matching the named free acid and
the ester from linoleate shortening. No double bond shift on
hydrolysis. ACOT2 P49753 is an optional long-chain matrix enzyme.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acot2 import StearateRelease, active, coa
from runs.contributions.l03_linoleate import c16
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DieneHydrolysis(StearateRelease):
    source = (
        "Assume C18 saturated 1 U midpoint and 1/T turnover also "
        "apply to a dilute C16 diene. Buffer water and H+."
    )


acid = cell.stock(matrix, "cis_7_10_hexadecadienoate", U)
parts: tuple[Component, ...] = (
    DieneHydrolysis(enzyme=active, ester=c16, acid=acid, free=coa),
    Access(pool=c16).named("matrix_n6_c16_access"),
)
# At fixed linoleate compare VLCAD entry. The alternative DECR1
# return from gamma-linolenate bypasses this free C16:2 thioester.
start: dict[Stock, Quantity] = {acid: 0 * U}

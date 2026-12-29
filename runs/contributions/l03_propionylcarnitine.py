"""Human-GEM MAR02598 P43155. PMC9898754 Table 1 supports
broad short-chain activity in recombinant human CRAT. Reuse
the same optional mitochondrial cohort as acetyl buffering.
Do not assign peroxisomal CROT to this exchange.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_crat import CarnitineBuffer, active, inner, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import propionyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PropionylBuffer(CarnitineBuffer):
    source = (
        "Assume matched dilute C2 and C3 esterification rates and "
        "unit equilibrium ratio, 1/(U² T) in either direction. "
        "No carnitine ester export in this pulse."
    )


ester = cell.stock(matrix, "propionylcarnitine", U)
parts: tuple[Component, ...] = (
    PropionylBuffer(enzyme=active, donor=propionyl, carnitine=inner, ester=ester, free=coa),
    Access(pool=propionyl).named("matrix_propionyl_access"),
)
# At equal valine or isoleucine input, each stored C3 withholds
# a PCC substrate and a CACT counterion. Reverse transfer can
# restore both at the cost of one matrix CoA.
start: dict[Stock, Quantity] = {ester: 0 * U}

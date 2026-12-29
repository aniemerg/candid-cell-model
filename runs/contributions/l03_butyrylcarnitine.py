"""Human-GEM MAR00161 P43155. Follow straight-chain C4 from
ACAA2. Use the same matrix CRAT, carnitine and free CoA as
acetyl buffering. No isobutyryl transfer in this reaction.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acads import butyryl
from runs.contributions.l07_crat import CarnitineBuffer, active, inner, coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ButyrylBuffer(CarnitineBuffer):
    source = (
        "Transfer the acetyl pulse symmetric 1/(U² T) coefficients "
        "to butyryl at dilute loads. Relative substrate affinity and "
        "equilibrium for C4 remain unknown."
    )


ester = cell.stock(matrix, "butyrylcarnitine", U)
parts: tuple[Component, ...] = (
    ButyrylBuffer(enzyme=active, donor=butyryl, carnitine=inner, ester=ester, free=coa),
)
# Each net ester releases one free CoA like ACOT9, but only
# the ester retains a carnitine that can return alongside C4
# substrate for ACADS. l03_acot9 allocates free butyryl-CoA.
start: dict[Stock, Quantity] = {ester: 0 * U}

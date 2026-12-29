"""Human-GEM MAR00163 net reaction. CROT remains peroxisomal
in l10_crot. PMC12643506 implicates CRAT in mouse heart and
skeletal muscle medium-chain acylcarnitine use. Transfer that
assignment to a conditional muscle matrix cohort. Supply ester
on the matrix side without inferring interorganelle transport.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_crat import CarnitineBuffer, active, inner, coa
from runs.contributions.l10_etf import octanoyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class OctanoylBuffer(CarnitineBuffer):
    source = (
        "Borrow acetyl exchange 1/(U² T) both ways in the dilute "
        "regime. No C8 specificity or equilibrium ratio measured "
        "for this human cohort. Reuse free CRAT and its turnover."
    )


ester = cell.stock(matrix, "octanoylcarnitine", U)
parts: tuple[Component, ...] = (
    OctanoylBuffer(enzyme=active, donor=octanoyl, carnitine=inner, ester=ester, free=coa),
)
# Compare MCAD electron delivery at fixed total C8. Each recovered
# octanoyl-CoA consumes one free CoA and restores one matrix
# carnitine for CACT or the competing acetyl buffer.
start: dict[Stock, Quantity] = {ester: 0 * U}

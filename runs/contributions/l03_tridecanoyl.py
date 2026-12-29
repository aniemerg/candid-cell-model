"""Human-GEM MAR02607. Select CPT2 P23786 for the C13 ester.
Borrow reversible C12 coefficients for both CPT2 and SLC25A20
(PMC8066319 shuttle scheme). Assume no odd-chain discrimination
in dilute exchange. Keep CPT2 and carrier turnover with C16.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_bbox1 import carrier, carnitine, inner, cpt2, coa
from runs.contributions.l03_odd_chain import chains
from runs.contributions.l08_cact_c12 import AcylPassage
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


ester_c = cell.stock(cytosol, "tridecanoylcarnitine", U)
ester_m = cell.stock(matrix, "tridecanoylcarnitine", U)
parts: tuple[Component, ...] = (
    AcylPassage(channel=carrier, enzyme=cpt2, outer=carnitine, inner=inner,
                ec=ester_c, em=ester_m, free=coa, acyl=chains[13]).named("c13_passage"),
    Access(pool=ester_m).named("matrix_tridecanoylcarnitine_access"),
    Access(pool=chains[13]).named("matrix_tridecanoyl_coa_access"),
)
# C15 shortening can now return C13 through CPT2, freeing one CoA
# and withholding five acetyl and one propionyl from full oxidation.
start: dict[Stock, Quantity] = {ester_c: 0 * U, ester_m: 0 * U}

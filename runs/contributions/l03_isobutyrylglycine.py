"""Human-GEM MAR03750. Use matrix GLYAT, one of two candidate
enzymes. doi:10.1016/j.csbj.2023.01.041 summarizes human extract
work with isobutyryl-CoA. Extract activity cannot identify individual
isoform rates. Borrow the reversible isovaleryl mass-action comparison,
including the weak reverse arm, in the same conditional hepatic cohort.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acad8 import isobutyryl
from runs.contributions.l03_glyat import GlycineConjugation, active, coa, glycine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


conjugate = cell.stock(matrix, "isobutyrylglycine", U)
route = GlycineConjugation(enzyme=active, ester=isobutyryl, amino=glycine,
                           conjugate=conjugate, free=coa).named("glyat_isobutyryl")
parts: tuple[Component, ...] = (
    route, Access(pool=isobutyryl).named("matrix_isobutyryl_access"),
)
# At fixed BCKDH and ACSM3 input, vary glycine. Each net conjugate
# holds one C4 branch away from ACAD8 and releases one CoA, while
# recovery consumes a CoA and restores the branched ETF donor.
start: dict[Stock, Quantity] = {conjugate: 0 * U}

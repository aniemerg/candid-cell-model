"""MAR10459 Q6IB77. Use the finite matrix donor already
available to GLYATL1. Restrict the glycine branch to cells
with GLYAT input. Keep the two conjugates and their nitrogen
contents distinct. No inference of urinary product fractions.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_glyat import GlycineConjugation, active, coa, glycine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glyatl1 import donor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PhenylacetylTransfer(GlycineConjugation):
    source = (
        "Use GEM reversibility. Borrow the isovaleryl branch 1 "
        "and 0.01/(U² T) coefficients for sensitivity to available "
        "acceptors, without assuming a measured equilibrium ratio."
    )


conjugate = cell.stock(matrix, "phenylacetylglycine", U)
parts: tuple[Component, ...] = (
    PhenylacetylTransfer(enzyme=active, ester=donor, amino=glycine, conjugate=conjugate, free=coa),
    Access(pool=donor).named("matrix_phenylacetyl_access"),
)
# At fixed total phenylacetyl groups each net glycine conjugate
# removes one nitrogen and releases one free CoA. A competing
# glutamine conjugate holds two nitrogen atoms per donor.
start: dict[Stock, Quantity] = {conjugate: 0 * U}

"""MAR11502. Reuse matrix GLYAT in the optional hepatic cohort.
Retain propionylglycine separately from propionylcarnitine. Both
routes return free CoA, but only the former sequesters glycine
away from serine and heme production.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_glyat import GlycineConjugation, active, coa, glycine
from runs.contributions.l10_propionyl import propionyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PropionylTransfer(GlycineConjugation):
    source = (
        "Q6IB77. Keep both GEM directions. Assume dilute C3 "
        "activity matches the illustrative C5 coefficients "
        "1 and 0.01/(U² T). No tissue equilibrium inferred."
    )


conjugate = cell.stock(matrix, "propionylglycine", U)
parts: tuple[Component, ...] = (
    PropionylTransfer(enzyme=active, ester=propionyl, amino=glycine, conjugate=conjugate, free=coa),
)
# Compare bicarbonate use at matched propionyl equivalents.
# Each reverse transfer returns one C3 for carboxylation with
# one nitrogen restored to the matrix glycine pool.
start: dict[Stock, Quantity] = {conjugate: 0 * U}

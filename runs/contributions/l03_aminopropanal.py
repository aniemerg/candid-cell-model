"""Human-GEM MAR00088, RHEA:30696. Select its ALDH2 candidate
for an illustrative matrix 3-aminopropanal pulse. This is a model
assignment without calibrated human substrate specificity. Keep
cytosolic polyamine-derived aldehyde separate because inner membrane
transfer is unresolved. Replace part of the generic aldehyde pulse
with this identified fraction for an equal-total comparison.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_oxidation import AldehydeOxidation, tetramer, nad, nadh
from runs.contributions.l12_upb1 import imported
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AminopropanalOxidation(AldehydeOxidation):
    source = (
        "Borrow the generic dilute 0.4/(U² T) ALDH2 coefficient. "
        "Use one NAD+ per C3 acid. Buffer water and protons. "
        "Only assembled tetramers contribute."
    )


substrate = cell.stock(matrix, "3_aminopropanal", U)
parts: tuple[Component, ...] = (
    AminopropanalOxidation(enzyme=tetramer, substrate=substrate, product=imported,
                           oxidized=nad, reduced=nadh),
)
# One NADH and one beta-alanine for ABAT per turnover. The next
# ALDH6A1 step can supply another NADH with C2 and C1 products.
start: dict[Stock, Quantity] = {substrate: 0 * U}

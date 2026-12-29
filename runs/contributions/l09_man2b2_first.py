"""R-HSA-6799581 resolved into separate hydrolyses. UniProt
Q9Y2E5, PMID 16115860: MAN2B2 cannot remove alpha1,3. Cleaving
alpha1,6 first leaves an alpha1,3 arm for MAN2B1. Both orders
feed MANBA and subsequent GlcNAc salvage. Count three mannoses
in branched, two in either intermediate, one in pair.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_man2b1 import active, branched
from runs.contributions.l09_mannose import MannoseRelease, alpha, pair, mannose, lysosome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class BranchedCut(MannoseRelease):
    source = (
        "Human MAN2B2 activities 34 versus 53 nmol/h/mg on branched "
        "and alpha1,6-only cores at pH 4, 37 C, 1 mM CoCl2 (Q9Y2E5). "
        "Borrow only the ratio for dilute 1/(U T) scaling. Assume "
        "unchanged catalytic availability in the acidic lumen."
    )


residual = cell.stock(lysosome, "alpha13_man2glcnac", U)
parts: tuple[Component, ...] = (
    Access(pool=branched).named("branched_man3glcnac_access"),
    BranchedCut(enzyme=alpha, substrate=branched, residual=residual, mannose=mannose,
                efficiency=(34 / 53) / (U * T)),
    # Assume the same alpha1,3 rate as for the untrimmed branch.
    MannoseRelease(enzyme=active, substrate=residual, residual=pair, mannose=mannose).named("man2b1_last_arm"),
)
start: dict[Stock, Quantity] = {residual: 0 * U}

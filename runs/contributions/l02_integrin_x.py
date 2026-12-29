"""R-HSA-2470555. Compare early and fibril-associated type X contacts.

PMID 12617725 reports alpha2beta1 involvement in cell attachment to
chick type X. Apply to accessible human trimer equivalents on two
matrix supports from PMID 2307289. Restrict contacts to immobilized
material, without assuming lack of soluble affinity. Divalent ions
buffered. Maximal one receptor per trimer equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col10a1 import mat, associated
from runs.contributions.l02_col22a1 import engaged
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixTypeXAvailability(Component):
    source = (
        "Share the immobilized trimer between detachment and contact "
        "at up to 2/T. Use type II 1 T unit encounter and 2 T "
        "residence on either support. Assume receptor release before "
        "leaving mats or fibrils, not a measured stabilization."
    )
    matrix: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(matrix, capacity=limit * matrix, grant=proportional)


early = cell.stock(cytosol, "itga2_itgb1_talin_col10_mat", U)
late = cell.stock(cytosol, "itga2_itgb1_talin_col10_fibril", U)
parts: tuple[Component, ...] = (
    MatrixTypeXAvailability(matrix=mat).named("type_x_mat_budget"),
    MatrixTypeXAvailability(matrix=associated).named("type_x_fibril_budget"),
    MatrixContact(receptor=engaged, matrix=mat, bound=early).named("alpha2_type_x_mat"),
    MatrixContact(receptor=engaged, matrix=associated, bound=late).named("alpha2_type_x_fibril"),
)
# Vary receptor load at matched type X secretion. Compare MMP2
# access and redistribution between supports. Both contacts hold
# one talin and three COL10A1 chains, late also holds one II/XI link.
# Hepatocyte totals (PMID 35579278) cannot set this cartilage input.
start: dict[Stock, Quantity] = {early: 0 * U, late: 0 * U}

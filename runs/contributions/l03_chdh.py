"""Q8NE62 RHEA:17433 names a generic acceptor. Adopt the
ubiquinone hypothesis of Human-GEM MAR08441 for matrix-facing
inner membrane CHDH. No assignment of this turnover to outer
membrane CHDH. Ignore voltage-independent exchange of aldehyde.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_slc25a48 import imported
from runs.contributions.l10_respiration import ubiquinone, ubiquinol
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixCholineOxidation(Component):
    source = (
        "Assume active enzyme retains its cofactor and quinone is "
        "accessible in the membrane. Borrow SLC25A48 unit choline "
        "midpoint and choose low Q dependence with one turnover "
        "per T at unit Q and saturating choline. No proton pumping."
    )
    enzyme: Stock = reads_amount(U)
    choline: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * q * choline / (1 * U + choline),
        per_cycle=[move(1, choline, aldehyde), move(1, q, qh2)], publish_extent=True,
    )


active = cell.stock(matrix, "inner_membrane_chdh", U)
aldehyde = cell.stock(matrix, "betaine_aldehyde", U)
route = MatrixCholineOxidation(enzyme=active, choline=imported, aldehyde=aldehyde,
                               q=ubiquinone, qh2=ubiquinol)
# PMID 29449567 Data 2 row 6838, nondividing human hepatocytes.
# Use 87.695 and 91.075 h mean for active fraction at 10 min/T.
loss = 0.693147 / (89.385 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Balance unit active inner membrane protein."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# At fixed choline entry vary CHDH. Each aldehyde formed supplies
# one QH2 to complex III and withholds one oxidant from complex II.
start: dict[Stock, Quantity] = {active: 1 * U, aldehyde: 0 * U}

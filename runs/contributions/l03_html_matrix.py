"""MAR01371. Human SHMT2 cleaves the (2S,3S) TMLHE product.
Retain 4-trimethylammoniobutanal in the matrix. Delivery to
cytosolic ALDH9A1 would require a transport assumption. Compete
with the distinct l10_html route that exports the intact substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_tmlhe import precursor
from runs.contributions.l07_shmt2 import shmt2, glycine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixHTMLCleavage(Component):
    source = (
        "doi:10.1038/s41467-024-47466-3 Fig 5c, Supplementary Table 4. "
        "Recombinant SHMT2 Km 0.80 mM, kcat 0.005/s versus SHMT1 "
        "0.122/s. Scale l10_html 0.1/T by the ratio at equivalent "
        "active site availability and 1 mM/U. Require PLP but no THF. "
        "Assume weak occupancy of existing tetramers across substrates."
    )
    enzyme: Stock = reads_amount(U)
    html: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    k = parameter((0.1 * 0.005 / 0.122) / T, nonnegative=True)
    split = cycle(rate=k * enzyme * html / (0.80 * U + html),
                  per_cycle=[move(1, html, aldehyde), form(1, gly)], publish_extent=True)


aldehyde = cell.stock(matrix, "trimethylaminobutyraldehyde", U)
route = MatrixHTMLCleavage(enzyme=shmt2, html=precursor, aldehyde=aldehyde, gly=glycine)
parts: tuple[Component, ...] = (
    route, Access(pool=precursor).named("matrix_html_access"),
)
# At matched TMLHE flux vary intact export. Every local C9 split
# supplies one C2 for glycine cleavage and leaves one C7 aldehyde.
start: dict[Stock, Quantity] = {aldehyde: 0 * U}

"""Human-GEM MAR06780. Select matrix GOT2 P00505 in the
listed forward direction. Maintain a distinct mitochondrial
4-hydroxyphenylpyruvate pool. TAT product is cytosolic and
access of the matrix product to HPDL is unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_got2 import active, alpha_ketoglutarate, glutamate
from runs.contributions.l03_yars2 import tyr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixTyrosineDonation(Component):
    source = (
        "Borrow phenylalanine side activity 0.01/(U² T). Assume "
        "dilute inputs and stable PLP on the active enzyme."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(0.01 / (U * U * T), nonnegative=True)
    donate = cycle(rate=transfer * enzyme * amino * acceptor,
                   per_cycle=[move(1, amino, keto), move(1, acceptor, product)], publish_extent=True)


hpp = cell.stock(matrix, "hydroxyphenylpyruvate", U)
parts: tuple[Component, ...] = (
    MatrixTyrosineDonation(enzyme=active, amino=tyr, keto=hpp,
                           acceptor=alpha_ketoglutarate, product=glutamate),
    Access(pool=tyr).named("matrix_tyrosine_access"),
)
# Count one Tyr diverted from YARS2 per new ketoacid. The amino
# group appears on the C5 pool available for EARS2 or GLUD1.
start: dict[Stock, Quantity] = {hpp: 0 * U}

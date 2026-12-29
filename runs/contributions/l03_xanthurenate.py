"""Human-GEM MAR03048, Q8N5Z0 RHEA:65885. PMC5819007
examines KAT-dependent xanthurenate production in mammalian
brain. Supply only a finite accessible matrix 3-hydroxykynurenine
fraction. KMO production outside the matrix and entry are unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_aadat import active, alpha_ketoglutarate, glutamate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class HydroxykynurenineTransfer(Component):
    source = (
        "Borrow l03_aadat dilute 2-oxoglutarate rate without "
        "a relative affinity estimate. Lump spontaneous cyclization, "
        "buffer released water and retain PLP on the enzyme."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * acceptor,
                     per_cycle=[move(1, donor, ring), move(1, acceptor, amino)], publish_extent=True)


donor = cell.stock(matrix, "3_hydroxykynurenine", U)
product = cell.stock(matrix, "xanthurenate", U)
parts: tuple[Component, ...] = (
    HydroxykynurenineTransfer(enzyme=active, donor=donor, acceptor=alpha_ketoglutarate,
                              ring=product, amino=glutamate),
)
# Xanthurenate gain counts glutamate supplied to P5CS. Less
# oxoglutarate remains for the kynurenate branch of AADAT.
start: dict[Stock, Quantity] = {donor: 0 * U, product: 0 * U}

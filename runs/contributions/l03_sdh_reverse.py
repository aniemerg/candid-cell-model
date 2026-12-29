"""Human-GEM MAR04652. PMC8803114 supports net reversal in human
cells with a reduced quinone pool and limited terminal oxidation.
Use the same assembled SDHA:B:C:D as l03_sdhb. Pair both gross
directions without a hard oxygen switch or a proton pump.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_sdhb import active, fumarate, succinate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import ubiquinone, ubiquinol


class FumarateReduction(Component):
    source = (
        "Assume dilute electron acceptor and quinol. Use one tenth "
        "of l03_sdhb forward coefficient as a sensitivity choice "
        "favoring oxidation at equal pools. No measured equilibrium "
        "constant implied. Share QH2 with complex III."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    k = parameter(0.1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=k * enzyme * acceptor * qh2,
                   per_cycle=[move(1, acceptor, product), move(1, qh2, q)],
                   publish_extent=True)


parts: tuple[Component, ...] = (
    FumarateReduction(enzyme=active, acceptor=fumarate, product=succinate, qh2=ubiquinol, q=ubiquinone),
    Access(pool=ubiquinol).named("respiratory_qh2_access"),
)
# At fixed total Q vary its reduced fraction and compare Q available
# to DHODH. Net succinate gain equals reverse minus forward extent.
start: dict[Stock, Quantity] = {}

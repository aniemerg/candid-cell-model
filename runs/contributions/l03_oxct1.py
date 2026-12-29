"""P55809 RHEA:24564, NCBI Gene 5019. Choose acetoacetate
as acceptor for matrix SCOT1 in an extrahepatic cohort with
OXCT2 absent. Use a short forward pulse and count active sites
on homodimers. Omit reverse transfer at low product levels.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oxct2 import acetoacetate, acetoacetyl, succinate, succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class KetoneActivation(Component):
    source = (
        "Track the enzyme-CoA thioester between half reactions. "
        "Assume one T per step at unit substrate, matching the "
        "2 T unit cycle of the OXCT2 comparison. No free CoASH "
        "released. Retain occupied enzyme until completion."
    )
    resting: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(
        rate=activity * resting * donor,
        per_cycle=[move(1, resting, bound), move(1, donor, spent)], publish_extent=True,
    )
    transfer = cycle(
        rate=activity * bound * acceptor,
        per_cycle=[move(1, bound, resting), move(1, acceptor, product)], publish_extent=True,
    )


active = cell.stock(matrix, "active_oxct1", U)
held = cell.stock(matrix, "oxct1_coa", U)
route = KetoneActivation(resting=active, bound=held, donor=succinyl, spent=succinate,
                          acceptor=acetoacetate, product=acetoacetyl)
# PMID 35579278 EV2 Tab3 row 4749 estimates 39500 copies per
# primary hepatocyte. Neither tissue nor active dimer count matches
# this pulse. No quantitative abundance transfer.
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("oxct1_free_access"),
    Access(pool=acetoacetate).named("matrix_acetoacetate_access"),
    degradation(active, 0.05 / T, source="Borrow OXCT2 resting lifetime of 20 T."),
)
# Compare SUCLA2 ATP production over a unit OXCT1 pulse. Succinate
# made by OXCT1 equals bound CoA plus cumulative acetoacetyl delivery.
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}

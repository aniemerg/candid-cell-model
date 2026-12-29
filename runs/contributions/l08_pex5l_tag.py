"""Reactome R-HSA-9033527. Start after PTS2 cargo release with
PEX5L:PEX7 at PEX13/14 and the resident PEX2/10/12 ligase. Count
one such active assembly per occupied site until extraction. Use
the recycling thioester branch (PMID 22371489).

Keep UBE2D1/2/3 capacity on the cytosolic face distinct from nuclear
UBE2D1. Allocate one already charged package on recruitment as in
l09_ube2d1. FEM1A sees less donor. PEX5L receives one ubiquitin,
which can later return through USP9X as free, unactivated ubiquitin.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex7 import site
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalUbiquitination(Component):
    source = (
        "Assume recruitment at 1 U/T for unit inputs and 1 T bound "
        "residence before transfer. Precharged donor recruitment is "
        "conditional on available receptor, with activation upstream."
    )
    occupied: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=recruitment * occupied * e2 * package,
                   per_cycle=[move(1, occupied, complexed), spend(1, e2), spend(1, package)],
                   publish_extent=True)
    tag = cycle(rate=transfer * complexed,
                per_cycle=[move(1, complexed, tagged), form(1, e2)], publish_extent=True)


occupied = cell.stock(cytosol, "pex5l_pex7_on_site", U)
e2 = cell.stock(cytosol, "free_cytosolic_ube2d", U)
bound = cell.stock(cytosol, "ub_ube2d_pex5l_pex7_on_site", U)
route = PeroxisomalUbiquitination(occupied=occupied, e2=e2, package=donor, complexed=bound, tagged=site)
parts: tuple[Component, ...] = (
    route, Access(pool=e2).named("cytosolic_ube2d_access"),
    synthesis(e2, 0.025 * U / T, source="Borrow nuclear E2 scenario supply at 0.25 U free."),
    degradation(e2, 0.1 / T, source="Assume 10 T free lifetime and protection during engagement."),
)
# Pulse occupied instead of tagged. Both occupied and bound include one PEX7.
start: dict[Stock, Quantity] = {occupied: 0 * U, e2: 0.25 * U, bound: 0 * U}

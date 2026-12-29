"""P11177 RHEA:19189. Human E1 alpha2 beta2, PMID 19081061.
Somatic PDHA1 competes with optional PDHA2 for imported beta
and lipoylated E2 core access. Treat coexpression as a conditional
comparison. Count each active tetramer once in l03_pdk4, which
combines E1 lipoyl acetylation, E2 transfer and E3 regeneration.
"""

from cellmodel import Component, Quantity, Stock, U, cycle, move, reads_amount, spend
from runs.contributions.l03_pdha2 import GermCellE1Assembly, beta, vacant
from runs.contributions.l06_tpk1 import tpp_m, apo, delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class SomaticE1Assembly(GermCellE1Assembly):
    source = (
        "CPX-376, PMID 11795479. Count two alpha and two beta per "
        "E1 tetramer. Borrow PDHA2 assembly kinetics with intact "
        "lipoyl arms. Route newly docked tetramers through TPP loading."
    )


class FirstSite(Component):
    source = (
        "Assume two equivalent initially vacant sites, buffered Mg "
        "and negligible activity until both occupied. Use l06_tpk1 "
        "apo as a one-vacancy PDC unit. That route fills site two."
    )
    empty: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    load = cycle(rate=2 * delivery.association * empty * donor,
                 per_cycle=[move(1, empty, partial), spend(1, donor)], publish_extent=True)


alpha = cell.stock(matrix, "free_pdha1", U)
empty = cell.stock(matrix, "pdc_two_vacant_tpp_sites", U)
assembly = SomaticE1Assembly(alpha=alpha, beta=beta, vacant=vacant, active=empty)
# Closed imported cohort. PMID 29449567 row 3311 human nondividing
# hepatocyte PDHB half-lives 67.992 and 69.194 h do not distinguish
# free beta from assembled enzyme. Retain short-pulse stability.
parts: tuple[Component, ...] = (
    FirstSite(empty=empty, donor=tpp_m, partial=apo),
    Access(pool=tpp_m).named("matrix_tpp_access"),
    assembly, Access(pool=beta).named("pdhb_access"), Access(pool=vacant).named("e1_site_access"),
)
# Compare 1 and 2 U beta at 2 U alpha and one vacancy without
# preexisting PDC. Each docking consumes two beta and supports
# repeated pyruvate-dependent acetyl-CoA delivery after two TPP.
# Count one TPP per partial unit and two per completed tetramer.
start: dict[Stock, Quantity] = {empty: 0 * U, alpha: 0 * U}

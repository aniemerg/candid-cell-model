"""P11177 RHEA:19189. Human E1 alpha2 beta2, PMID 19081061.
Somatic PDHA1 competes with optional PDHA2 for imported beta
and lipoylated E2 core access. Treat coexpression as a conditional
comparison. Count each active tetramer once in l03_pdk4, which
combines E1 lipoyl acetylation, E2 transfer and E3 regeneration.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_pdha2 import GermCellE1Assembly, beta, vacant
from runs.contributions.l03_pdk4 import pdc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class SomaticE1Assembly(GermCellE1Assembly):
    source = (
        "PMID 16436377 compared assembled E1 activities. Borrow "
        "PDHA2 assembly scale (0.25 U/T at two U of each subunit "
        "and one vacancy) by assumption. Require TPP-replete medium "
        "and intact lipoyl arms. No isolated PDHB catalysis."
    )


alpha = cell.stock(matrix, "free_pdha1", U)
assembly = SomaticE1Assembly(alpha=alpha, beta=beta, vacant=vacant, active=pdc)
# Closed imported cohort. PMID 29449567 row 3311 human nondividing
# hepatocyte PDHB half-lives 67.992 and 69.194 h do not distinguish
# free beta from assembled enzyme. Retain short-pulse stability.
parts: tuple[Component, ...] = (
    assembly, Access(pool=beta).named("pdhb_access"), Access(pool=vacant).named("e1_site_access"),
)
# Compare 1 and 2 U beta at 2 U alpha and one vacancy without
# preexisting PDC. Each docking consumes two beta and supports
# repeated pyruvate-dependent acetyl-CoA delivery to citrate synthase.
start: dict[Stock, Quantity] = {alpha: 0 * U}

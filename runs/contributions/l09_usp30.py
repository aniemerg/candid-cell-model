"""R-HSA-9674131, PMIDs 30700497 and 31131315. Use only the
peroxisomal USP30 cohort. Treat the K209-tagged species as accessible
in the curated route, without inferring site exclusivity. The product
retains PEX5 phosphorylation, its ATM dimer and occupied import site.
It can take a fresh charged E2 before another p62 encounter.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_usp9x import ReleaseReceptor
from runs.contributions.l09_atm_pex5 import marked
from runs.contributions.l09_pex5_k209 import tagged
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalEditing(ReleaseReceptor):
    source = (
        "Borrow USP9X 2/(U T) binding and 2/T cleavage on a different "
        "PEX5 form. Assume committed binding, buffered water, one "
        "Ub returned to cytosol and immediate enzyme reuse."
    )


active = cell.stock(cytosol, "peroxisomal_active_usp30", U)
bound = cell.stock(cytosol, "usp30_atm_p_pex5_k209ub", U)
parts: tuple[Component, ...] = (
    PeroxisomalEditing(enzyme=active, client=tagged, bound=bound,
                       receptor=marked, ub=ubiquitin),
    Access(pool=active).named("peroxisomal_usp30_access"),
    Access(pool=tagged).named("pex5_k209ub_access"),
    synthesis(active, 0.025 * U / T, source="Assume 0.25 U steady free sites for limited editing."),
    degradation(active, 0.1 / T, source="Borrow 10 T free lifetime, protect bound USP30."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, bound: 0 * U}

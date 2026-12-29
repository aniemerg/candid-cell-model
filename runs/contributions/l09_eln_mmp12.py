"""R-HSA-1566962, Shapiro et al. PMID 8226919 (human macrophage
elastase). Follow one susceptible elastic fibre patch per existing
fibulin-5 docking site. Exclude isolated tropoelastin lysine stocks,
which count chemical groups and cannot specify intact patch number.
Compare LOXL1 localization and collagen XII processing at fixed MMP12.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_loxl1 import site
from runs.contributions.l02_mmp12 import active
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElastinTurnover(AggrecanCollagenase):
    source = (
        "Assume access to unoccupied sites only. Lump proteolysis "
        "to loss of docking competence with one recovered MMP12, "
        "one elastin fragment set and one displaced FBLN5 equivalent. "
        "Borrow matrix capture 1/(U T) and 5 T residence from MMP13. "
        "Fragment set size and fibulin integrity unresolved."
    )


held = cell.stock(cytosol, "matrix_mmp12_eln_fbln5", U)
fragments = cell.stock(cytosol, "matrix_mmp12_eln_fragment_sets", U)
displaced = cell.stock(cytosol, "matrix_displaced_fbln5_equivalents", U)
parts: tuple[Component, ...] = (
    ElastinTurnover(enzyme=active, substrate=site, bound=held, residual=fragments, released=displaced),
    Access(pool=active).named("free_mmp12_access"),
    Access(pool=site).named("eln_fbln5_access"),
)
# Site + LOXL1-bound + held + fragments counts original patches.
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, fragments, displaced)}

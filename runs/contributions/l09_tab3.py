"""Q8N5C8. PMIDs 21976705 and 22081109, cultured-cell autophagy
and exchange of Beclin for TAK1. Assume the same accessible ATG14
cohort and a common TAK1 docking site for the two paralogs. At fixed
TAB2 and TAK1, TAB3 changes availability of both Beclin for ULK1
and TAK1 for TAB2. Follow both closed adaptor cohorts separately.
No kinase flux or chain specificity inferred from occupancy.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_tab2 import TabPartition, site, tak
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


tab, held, recruited = (
    cell.stock(cytosol, name, U) for name in ("available_tab3", "tab3_beclin_atg14", "tab3_tak1")
)
parts: tuple[Component, ...] = (
    Access(pool=tab).named("tab3_access"),
    Access(pool=tak).named("tak1_tab_access"),
    TabPartition(inhibitor=tab, partner=site, bound=held).named("tab3_beclin"),
    TabPartition(inhibitor=tab, partner=tak, bound=recruited).named("tab3_tak1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tab, held, recruited)}

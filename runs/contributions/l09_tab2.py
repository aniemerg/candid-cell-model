"""Q9NYJ8. PMIDs 21976705 and 22081109 report cytosolic
Beclin 1 binding and autophagy-associated TAB2 redistribution
to TAK1. Select unprimed ATG14-associated Beclin as accessible.
Treat the two contacts as exclusive. Compare ULK1 priming and PI3P
production with a pulse of binding-competent TAK1. Count one TAB2
per complex. No inference of TAK1 catalytic activation from binding.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ulk import site
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TabPartition(InhibitorBinding):
    source = (
        "Borrow l09_beclin 1 T encounter at unit partner and 2 T "
        "residence. Assume equal exchange at both partners and "
        "inaccessible Beclin while bound. TAB3 shares both partners."
    )


tab, tak, held, recruited = (
    cell.stock(cytosol, name, U) for name in (
        "available_tab2", "tab2_accessible_tak1", "tab2_beclin_atg14", "tab2_tak1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=tab).named("tab2_access"),
    # TAB2:TAK1 pairs are also taken by receptor-bound EDARADD in l05_edaradd. One policy, owned here.
    Access(pool=recruited).named("l09_tab2_tak1_pair_access"),
    TabPartition(inhibitor=tab, partner=site, bound=held).named("tab2_beclin"),
    TabPartition(inhibitor=tab, partner=tak, bound=recruited).named("tab2_tak1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tab, tak, held, recruited)}

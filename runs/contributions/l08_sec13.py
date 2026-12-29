"""Finite soluble SEC13 cohort during recovery of secretory traffic.

P55735, PMID 17499046 and UniProt SEC31A describe a 2:2 outer-coat
edge. CPX-873 and the homologous Nup145C-Sec13 structure
doi:10.1038/nsmb.1713 motivate one SEC13 per NUP96-containing human
Y assembly. Accessibility to both sets of partners in a common pulse
is an assumption. Pre-existing GATOR2 retains its own SEC13.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ran_nup import accessible
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Sec13Partition(Component):
    source = (
        "Assume one SEC31A dimer plus remaining coat partners per "
        "incremental COPII slot, normalized to one edge equivalent. "
        "Do not equate one edge with a vesicle. Other Y subunits are "
        "preassociated with NUP96. At unit inputs allow equal SEC13 "
        "demand on both routes, with stable assemblies over the pulse."
    )
    sec13: Stock = reads_amount(U)
    edge: Stock = reads_amount(U)
    y_set: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    coat_rate = parameter(0.5 / (U * U * T), nonnegative=True)
    pore_rate = parameter(1 / (U * T), nonnegative=True)
    access = share(sec13, capacity=limit * sec13, grant=proportional)
    complete_edge = cycle(rate=coat_rate * edge * sec13 * sec13,
                          per_cycle=[spend(1, edge), spend(2, sec13), form(1, coat)],
                          publish_extent=True)
    complete_y = cycle(rate=pore_rate * y_set * sec13,
                       per_cycle=[spend(1, y_set), spend(1, sec13), form(1, y)],
                       publish_extent=True)


sec13 = cell.stock(cytosol, "free_sec13", U)
edge = cell.stock(cytosol, "sec31a_dimer_coat_sets", U)
y_set = cell.stock(cytosol, "nup96_y_sets_without_sec13", U)
route = Sec13Partition(sec13=sec13, edge=edge, y_set=y_set, coat=free, y=accessible)
parts: tuple[Component, ...] = (
    route,
    # p125A in l11_sec23ip_edge holds these same SEC31A dimer sets before
    # completion, beside the bare completion here. One policy, owned here.
    Access(pool=edge).named("sec31a_dimer_coat_sets_access"),
)
# Vary Y sets with equal ER cargo, SEC13 and edge. Follow Golgi delivery.
# SEC13 depletion equals twice edge completions plus Y completions.
start: dict[Stock, Quantity] = {sec13: 0 * U, edge: 0 * U, y_set: 0 * U}

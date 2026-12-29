"""A single-cell epithelial contact with finite external CDH1 sites.
Follow depletion of free cis clusters and the resulting delay in
CTNNA1 return. Each occupied cluster retains two local tails and
one or two opposing sites. No second-cell cytoskeleton modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cis import beta, gamma
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinTrans(Component):
    source = (
        "Reactome 99 R-HSA-9934410 PMIDs 9700170 and 25600236. "
        "Resolve ectodomain contacts on a preclustered subset only, "
        "with permissive cortical actin and buffered extracellular Ca. "
        "Assume independent arms and borrow l02_nrxn2 1/(U T) per "
        "available site pair and 0.5/T per bond. Lateral dispersion "
        "requires both arms to disengage."
    )
    cluster: Stock = reads_amount(U)
    opposing: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    first = cycle(rate=2 * bind * cluster * opposing,
                  per_cycle=[move(1, cluster, one), spend(1, opposing)])
    second = cycle(rate=bind * one * opposing,
                   per_cycle=[move(1, one, two), spend(1, opposing)], publish_extent=True)
    loosen = cycle(rate=2 * off * two, per_cycle=[move(1, two, one), form(1, opposing)])
    free = cycle(rate=off * one, per_cycle=[move(1, one, cluster), form(1, opposing)])


opposing = cell.stock(cytosol, "apposed_cdh1_sites", U)
parts: tuple[Component, ...] = (Access(pool=opposing).named("apposed_cdh1_access"),)
start: dict[Stock, Quantity] = {opposing: 0 * U}
for name, cluster in (("beta", beta), ("gamma", gamma)):
    one = cell.stock(cytosol, "cdh1_single_trans_" + name, U)
    two = cell.stock(cytosol, "cdh1_double_trans_" + name, U)
    parts += (
        Access(pool=cluster).named("cdh1_cis_access_" + name),
        Access(pool=one).named("cdh1_single_trans_access_" + name),
        CadherinTrans(cluster=cluster, opposing=opposing, one=one, two=two).named("cdh1_trans_" + name),
    )
    start.update({one: 0 * U, two: 0 * U})

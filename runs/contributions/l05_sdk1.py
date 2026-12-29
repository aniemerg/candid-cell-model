"""R-HSA-373745. PMID 12230981 retinal Sidekick homophily.
PMC5045292 supports overlapping cis and trans interfaces. Assume
one local and one external SDK1 in trans, two local chains in cis.
PMC2863080 supports MAGI-dependent localization with SDK2 as
the retinal exemplar. Transfer a single local MAGI1 recruitment
step to the trans contact as a conditional approximation.

Compare mobile MAGI1 and cis dimers at matched SDK1 arrival with
variable partner availability. Count a neighbor as a boundary
site, separately from local molecules delivered via COPII. Each
tether retains one neighbor, one local SDK1 and one MAGI1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_igsf5 import free as magi
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SidekickContact(Component):
    source = (
        "Assume equal unit encounter rates, 2 T dimer lifetimes, "
        "a symmetry factor for local partners and 1 T MAGI residence. "
        "Ignore surface loss during contact redistribution."
    )
    local: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=on * local * local / 2, per_cycle=[spend(2, local), form(1, cis)])
    split = cycle(rate=off * cis, per_cycle=[spend(1, cis), form(2, local)])
    bind = cycle(rate=on * local * neighbor, per_cycle=[move(1, local, trans), spend(1, neighbor)],
                 publish_extent=True)
    unbind = cycle(rate=off * trans, per_cycle=[move(1, trans, local), form(1, neighbor)])
    dock = cycle(rate=on * trans * scaffold, per_cycle=[move(1, trans, held), spend(1, scaffold)])
    leave = cycle(rate=release * held, per_cycle=[move(1, held, trans), form(1, scaffold)])


er, loaded, outbound, golgi, surface, opposite, cis, trans, held = states = tuple(
    cell.stock(cytosol, "sdk1_" + name, U)
    for name in ("er", "copii", "outbound", "golgi", "surface", "neighbor", "cis", "trans", "trans_magi1")
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("sdk1_export"),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("sdk1_delivery"),
    Access(pool=surface).named("sdk1_surface_access"),
    Access(pool=trans).named("sdk1_trans_access"),
    SidekickContact(local=surface, neighbor=opposite, cis=cis, trans=trans, scaffold=magi, held=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

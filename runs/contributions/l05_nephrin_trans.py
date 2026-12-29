"""R-HSA-373732. PMID 14633607 supports homophilic adhesion.
Each trans contact uses one delivered local nephrin and one finite
opposing site. l12_nphs1.dimer is a two-tail unit producing six
cytosolic NCK motifs. Group two local contacts into one such unit
to keep all six motifs on this cell. This grouping is bookkeeping,
without inferring a tetramer or access to the neighboring cytoplasm.

Vary opposing sites at fixed ER input. Compare CASK capture and
KIRREL-dependent NCK recruitment. A single contact retains one
partner. Count two partners and two local chains in each paired
unit including downstream states. Neglect release after grouping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_nphs1 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NephrinTrans(Component):
    source = "Borrow SDK1 unit encounters and 2 T contact residence. Assume competent surface glycoform."
    local: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    grouped: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * local * neighbor, per_cycle=[move(1, local, contact), spend(1, neighbor)],
                 publish_extent=True)
    release = cycle(rate=off * contact, per_cycle=[move(1, contact, local), form(1, neighbor)])
    group = cycle(rate=on * contact * contact / 2, per_cycle=[spend(2, contact), form(1, grouped)],
                  publish_extent=True)


er, loaded, outbound, golgi, surface, opposite, contact = states = tuple(
    cell.stock(cytosol, "nphs1_" + name, U)
    for name in ("er", "copii", "outbound", "golgi", "surface", "neighbor", "trans_contact")
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("nphs1_export"),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("nphs1_delivery"),
    NephrinTrans(local=surface, neighbor=opposite, contact=contact, grouped=dimer),
    Access(pool=contact).named("nphs1_single_contact_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

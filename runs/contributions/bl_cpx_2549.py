'Human Complex Portal CPX-2549, complex-9606.tsv line 2291. NXF5-NXT2 mRNA nuclear export factor complex. NXF5 Q9H1B4 x2, NXT2 Q9NPJ8 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion).'

# NXF5 can bind NXT2 instead of NXT1 and recruit a second pair. NXF1, NXF2 and NXF3 also use
# NXT2. Restrict the inferred route to the same optional CFAP61 message as the existing NXT2
# comparisons.
# Use the message as an illustrative bulk export cargo, without implying selectivity or
# coexpression. Borrow the l04_nxt2 transit convention. One message and two pairs enter a
# loaded state. Return the intact carrier and deliver the message once, lumping pore crossing
# and factor return.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_nxt2 as export
from runs.contributions.l04_adar2 import HostDelivery
from runs.contributions.l04_nxt2 import free as nxt2
from runs.contributions.l08_assembly import nxf5 as nxf5
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus


class Contact(Component):
    source = 'Human Complex Portal CPX-2549, complex-9606.tsv line 2291. NXF5-NXT2 mRNA nuclear export factor complex. NXF5 Q9H1B4 x2, NXT2 Q9NPJ8 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class SymmetricContact(Component):
    source = "Two identical units per assembled pair. Count unordered encounters once."
    single: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


pair = cell.stock(nucleus, "cpx_2549_pair", U)
complete = cell.stock(nucleus, "cpx_2549_complete", U)
loaded = cell.stock(nucleus, "cpx_2549_loaded", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("cpx_2549_pair_access"),
    Contact(left=nxf5, right=nxt2, joined=pair).named("cpx_2549_pair_contact"),
    Access(pool=complete).named("cpx_2549_complete_access"),
    SymmetricContact(single=pair, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_2549_complete_contact"),
    HostDelivery(nuclear=export.incoming, receptor=complete, loaded=loaded,
                 message=export.target.targets["cfap61"][0],
                 capture=0.3 / (U * T),
                 transit=0.2 / T).named("cpx_2549_export"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    complete: 0 * U,
    loaded: 0 * U,
}

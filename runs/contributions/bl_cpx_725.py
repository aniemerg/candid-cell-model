'Human Complex Portal CPX-725, complex-9606.tsv line 241. NXF1-NXT1 mRNA nuclear export factor complex. NXF1 Q9UBU9 x2, NXT1 Q9UKK6 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 25628361.'

# A two-pair TAP receptor can recruit the same TREX-held, CBC-bound Am RNA as one TAP pair.
# Count one transcript per tetramer and return the TREX scaffold at capture. The receptor is
# unavailable for single-pair delivery, other RNAs or disassembly until transit.
# R-HSA-159101 and R-HSA-75096 motivate the capture and pore route. The 2:2 state is a
# conditional bulk RNA carrier, without inferring a requirement for every message. Read NUP98
# for docking and NUP62 for passage. Assume the auxiliary pair dissociates and returns to the
# nucleus at pore arrival. The second pair and CBC stay on the RNA through the existing
# ATP-dependent DDX19 release.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_nxf1 as tap
from runs.contributions.l04_nxf1 import pair as pair
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus


class Contact(Component):
    source = 'Human Complex Portal CPX-725, complex-9606.tsv line 241. NXF1-NXT1 mRNA nuclear export factor complex. NXF1 Q9UBU9 x2, NXT1 Q9UKK6 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 25628361. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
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
    off_rate = parameter(0.15 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


class DoubleTap(Component):
    source = 'R-HSA-159101 and R-HSA-75096 motivate the capture and pore route. The 2:2 state is a conditional bulk RNA carrier, without inferring a requirement for every message. Read NUP98 for docking and NUP62 for passage. Assume the auxiliary pair dissociates and returns to the nucleus at pore arrival. The second pair and CBC stay on the RNA through the existing ATP-dependent DDX19 release.'
    cargo: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    capture = parameter(0.45 / (U * T), nonnegative=True)
    docking = parameter(0.3 / (U * T), nonnegative=True)
    transit = parameter(0.25 / T, nonnegative=True)
    load = cycle(
        rate=capture * carrier * cargo,
        per_cycle=[spend(1, carrier), spend(1, cargo), form(1, scaffold), form(1, loaded)],
        publish_extent=True,
    )
    dock = cycle(
        rate=docking * loaded * (resident + primed),
        per_cycle=[spend(1, loaded), form(1, docked)], publish_extent=True,
    )
    _availability = (tap.npc.route.background + channel) / tap.npc.route.background
    deliver = cycle(
        rate=transit * docked * _availability,
        per_cycle=[spend(1, docked), form(1, pair), form(1, arrived)], publish_extent=True,
    )


complete = cell.stock(nucleus, "cpx_725_complete", U)
loaded = cell.stock(nucleus, "cpx_725_trex_released", U)
docked = cell.stock(nucleus, "cpx_725_nup98_docked", U)
parts: tuple[Component, ...] = (
    Access(pool=complete).named("cpx_725_complete_access"),
    SymmetricContact(single=pair, joined=complete).named("cpx_725_complete_contact"),
    DoubleTap(cargo=tap.trex.bound, scaffold=tap.trex.free, carrier=complete,
              loaded=loaded, docked=docked, resident=tap.resident, primed=tap.primed,
              channel=tap.npc.channel, arrived=tap.arrived, pair=pair).named("cpx_725_exit"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
    loaded: 0 * U,
    docked: 0 * U,
}

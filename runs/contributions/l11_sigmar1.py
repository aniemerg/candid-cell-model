"""Compare IP3R3 discharge and BiP client capture as ER calcium falls.

Protected holds one SIGMAR1 and a conducting tetramer. Count it in
both totals. Only BiP-bound receptor sequesters one BiP. Released
calcium enters the existing cytosolic pool before mitochondrial uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l08_itpr3 as channel
from runs.contributions.l05_ficd import bip
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StoreSensing(Component):
    source = (
        "Q99720 PMID 17981125 ER-mitochondrial contacts, calcium-sensitive "
        "SIGMAR1-BiP dissociation and prolonged IP3R signaling. Assume "
        "rapid calcium sensing without sequestration, 1 U store midpoint "
        "and 1 T unit encounters. Model prolongation as half-speed basal "
        "closing while chaperoned, a testable assumption. Retain channel "
        "permeability and high-calcium inhibition. No mitochondrial "
        "bypass or estimate of single-channel dwell time."
    )
    sensor: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    closing = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * sensor * chaperone * store / (half + store),
                 per_cycle=[move(1, sensor, resting), spend(1, chaperone)])
    leave = cycle(rate=release * resting * half / (half + store),
                  per_cycle=[move(1, resting, sensor), form(1, chaperone)])
    stabilize = cycle(rate=binding * sensor * opened,
                      per_cycle=[move(1, opened, protected), spend(1, sensor)])
    conduct = flow(source=store, target=cyt, rate=channel.route.conductance * protected * store,
                   publish_total=True)
    close = cycle(rate=closing * protected, per_cycle=[move(1, protected, closed), form(1, sensor)])
    inhibit = cycle(rate=channel.route.inhibition * protected * cyt / (channel.route.low_affinity + cyt),
                    per_cycle=[move(1, protected, refractory), form(1, sensor)])


free, resting, protected = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_sigmar1", "sigmar1_bip", "sigmar1_open_itpr3"))
parts: tuple[Component, ...] = (
    Access(pool=free).named("sigmar1_partner_access"),
    Access(pool=protected).named("sigmar1_itpr3_exit"),
    StoreSensing(sensor=free, chaperone=bip, resting=resting, opened=channel.opened,
                 protected=protected, closed=channel.closed, refractory=channel.refractory,
                 store=channel.stored, cyt=channel.calcium),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""ON bipolar comparison. Set l11_gnao1.signaling.receptor_drive
to zero to remove background activation. Supply Golgi-ready mGluR6,
glutamate and Go. Set closure.binding to 1/(U T) for retinal coupling.
Compare calcium arrival as RGS activity varies. One beta-gamma per
blocked channel, one glutamate per activated receptor unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import SurfaceDelivery
from runs.contributions.l11_eaat2 import outside
from runs.contributions.l11_gnao1 import trimer, active, partner, gtp, gdp
from runs.contributions.l11_trpm1 import channels
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Occupancy(SkaPairing):
    source = (
        "O15303 PMID 17405131 Golgi localization and PMID 23452348 "
        "glutamate response. Assume mature dimer delivery over 2 T, "
        "one effective occupied site for activation, contact 1/(U T) "
        "and 0.5/T escape. Stable receptor pulse."
    )


class GoActivation(Component):
    source = (
        "PMC3365217 retinal mGluR6-Go coupling. Borrow l11_gnao1 "
        "exchange at 1/T per trimer at unit receptor and GTP. Retain "
        "liganded receptor and reuse GNAO1 hydrolysis and reassembly."
    )
    receptor: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=exchange * receptor * resting * gtp,
                     per_cycle=[move(1, resting, active), form(1, partner), move(1, gtp, gdp)],
                     publish_extent=True)


class ChannelClosure(SkaPairing):
    source = (
        "PMC3365217 TRPM1 inhibition by beta-gamma. Assume one dimer "
        "suffices for closure, 2 T residence and protection until release. "
        "Only enable in ON bipolar context."
    )


golgi, free, bound, blocked = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "golgi_grm6", "surface_grm6", "glutamate_grm6", "trpm1_beta_gamma"))
closure = ChannelClosure(first=channels, second=partner, pair=blocked, binding=0 / (U * T))
parts: tuple[Component, ...] = (
    SurfaceDelivery(arrived=golgi, exposed=free).named("grm6_delivery"),
    Occupancy(first=free, second=outside, pair=bound),
    GoActivation(receptor=bound, resting=trimer, active=active, partner=partner, gtp=gtp, gdp=gdp),
    Access(pool=trimer).named("go_trimer_access"),
    closure, Access(pool=channels).named("trpm1_channel_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}

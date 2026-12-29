"""P22459 206445, 206489-90. PMID 9914394 compared Kv1.4 currents
in mammalian cells and cardiac myocytes. Represent the transient outward
component with inactivation during depolarization. Do not assume sustained
delayed rectification for an isolated Kv1.4 homomer. Ignore heteromers,
auxiliary proteins and recovery after repolarization during this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransientOutwardCurrent(Component):
    source = (
        "Assume assembly of four folded chains by dimer pairing, borrowing "
        "GIRK2 rates. Under an outward clamp assume rapid opening followed "
        "by inactivation in half a T. Use the common GIRK efflux scale. "
        "Model T measures cohort progression, not electrophysiological time."
    )
    single: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    shut: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    opening = parameter(4 / T, nonnegative=True)
    inactivation = parameter(2 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * single * single, per_cycle=[spend(2, single), form(1, pair)])
    finish = cycle(rate=association * pair * pair, per_cycle=[spend(2, pair), form(1, channel)])
    activate = flow(source=shut, target=conducting, rate=opening * shut)
    stop = flow(source=conducting, target=spent, rate=inactivation * conducting)
    outward = flow(source=inside, target=outside, rate=permeability * conducting * inside, publish_total=True)


single, pair, channel, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "kcna4_" + name, U)
    for name in ("chain", "pair", "er", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
pulse = TransientOutwardCurrent(single=single, pair=pair, channel=channel, shut=closed,
                                conducting=opened, spent=inactive, inside=potassium_in, outside=potassium_out)
export = coat.Budding(cargo=channel, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("kcna4_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("kcna4_delivery")
parts: tuple[Component, ...] = (pulse, export, delivery)
# Optional stable protein cohort. Compare four chain units to one preformed channel.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (single, pair, channel, loaded, outbound, golgi, closed, opened, inactive)
}

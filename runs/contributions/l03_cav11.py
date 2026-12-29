"""Skeletal muscle pulse. CPX-8740 Identifiers (orthology, ECO:0005544).
Count the two Q9NY47 cleavage products as one processed alpha2delta2 pair.
https://pmc.ncbi.nlm.nih.gov/articles/PMC7351834/ distinguishes rapid
RyR1 coupling from slower adult Cav1.1 conduction. Apply a sustained
depolarization to newly delivered channels. Borrow the common store and
SERCA retrieval as a surrogate, without inferring cardiac RyR2 coupling.
No additional protein production or retirement in this finite cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l12_cav12 import bath, calcium, stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkeletalAssembly(Component):
    source = "CPX-8740. Lump assembly at an assumed 1 U/T with unit processed components."
    pore: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    combine = cycle(rate=association * pore * pair * beta * gamma,
                    per_cycle=[spend(1, pore), spend(1, pair), spend(1, beta), spend(1, gamma),
                               form(1, assembled)], publish_extent=True)


class SkeletalActivation(Component):
    source = (
        "Assume fourfold faster sensor movement than pore opening. Borrow "
        "Cav1.2 termination and release scales. RyR1 activation is independent "
        "of Ca influx. The implicit voltage clamp supports inward current."
    )
    shut: Stock = reads_amount(U)
    triggered: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    releasing: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    sensing = parameter(2 / T, nonnegative=True)
    opening = parameter(0.5 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    entry = parameter(0.5 / (U * T), nonnegative=True)
    coupling = parameter(2 / (U * T), nonnegative=True)
    discharge = parameter(2 / (U * T), nonnegative=True)
    sense = flow(source=shut, target=triggered, rate=sensing * shut)
    activate = flow(source=triggered, target=conducting, rate=opening * triggered)
    close = flow(source=conducting, target=inactive, rate=closure * conducting)
    influx = flow(source=outside, target=inside, rate=entry * conducting * outside, publish_total=True)
    recruit = flow(source=available, target=releasing, rate=coupling * (triggered + conducting) * available)
    release = flow(source=store, target=inside, rate=discharge * releasing * store, publish_total=True)
    finish = flow(source=releasing, target=spent, rate=closure * releasing)


pore, pair, beta, gamma = (
    cell.stock(cytosol, name, U) for name in ("er_cacna1s", "er_cacna2d2_pair", "er_cacnb1", "er_cacng1")
)
assembled, loaded, outbound, golgi, shut, triggered, conducting, inactive = (
    cell.stock(cytosol, "cpx8740_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "closed", "triggered", "open", "inactive")
)
ready, releasing, spent = (
    cell.stock(cytosol, "sr_ryr1_" + name, U) for name in ("ready", "open", "spent")
)
assembly = SkeletalAssembly(pore=pore, pair=pair, beta=beta, gamma=gamma, assembled=assembled)
export = coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("cpx8740_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=shut).named("cpx8740_delivery")
pulse = SkeletalActivation(shut=shut, triggered=triggered, conducting=conducting, inactive=inactive,
                           available=ready, releasing=releasing, spent=spent, outside=bath,
                           inside=calcium, store=stored)
parts: tuple[Component, ...] = (assembly, export, delivery, pulse)
# Supply the four matched ER cohorts to engage one unit of RyR1 capacity.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (pore, pair, beta, gamma, assembled, loaded, outbound, golgi,
                               shut, triggered, conducting, inactive, releasing, spent)
}
start[ready] = 1 * U

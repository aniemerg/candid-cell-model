"""Q13002 391239-42 and 391270. doi:10.1038/nature19352 resolves
a closed desensitized GluK2 tetramer. Allocate ER GluK2 between the
existing GluK2/4 route and homomers. Assume rapid ligand equilibration
with negligible sequestration from the common glutamate pulse. Trace
sodium alone under inward drive, omitting voltage feedback.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_kainate import k2
from runs.contributions.l06_gluk import glutamate
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GluK2Homomer(Component):
    source = (
        "Q13002. Borrow GluA4 assembly rates and GluK2/4 inactivation, "
        "recovery and influx scales. Set half gating at 1 U extracellular "
        "glutamate. One T for activation at that level. Assume a 2/T "
        "assembly ceiling across consumers of free ER subunits."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(chain, capacity=limit * chain, grant=proportional)
    pairing = parameter(0.125 / (U * T), nonnegative=True)
    completion = parameter(0.25 / (U * T), nonnegative=True)
    activation = parameter(2 / T, nonnegative=True)
    decay = parameter(4 / T, nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    bind = cycle(rate=pairing * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])
    finish = cycle(rate=completion * pair * pair, per_cycle=[spend(2, pair), form(1, assembled)])
    gate = flow(source=closed, target=opened, rate=activation * closed * ligand / (ligand + 1 * U))
    desensitize = flow(source=opened, target=inactive, rate=decay * opened)
    reset = flow(source=inactive, target=closed, rate=recovery * inactive)
    enter = flow(source=outside, target=inside, rate=conductance * opened * outside, publish_total=True)


pair, er, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "gluk2_homomer_" + stage, U)
    for stage in ("pair", "er", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
pulse = GluK2Homomer(chain=k2, pair=pair, assembled=er, closed=closed, opened=opened, inactive=inactive,
                      ligand=glutamate, outside=sodium_out, inside=sodium_in)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("grik2_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("grik2_delivery")
parts: tuple[Component, ...] = (pulse, export, delivery)
# All homomers derive from the pre-existing optional ER subunit pulse.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (pair, er, loaded, outbound, golgi, closed, opened, inactive)
}

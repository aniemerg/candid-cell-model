"""O95264 RHEA:34963. Select A3B2 from the HEK293T plasma membrane
study (Biophys J, PII S0006349513007996) over isolated receptor 2:3
AFM estimates in PMID 16116092. Assume separated B chains and one
functional A-A interface. PMID 9950429 supports altered conductance.
Follow Na only, with other ions and inward voltage drive buffered.

At fixed A, serotonin and COPII compare homomer delivery and Na/K pump
demand with versus without B. Count three A and two B per pentamer,
one bound agonist per open or inactive AB channel. Existing A and
agonist allocations also cover other receptor types.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, spend, reads_amount
from runs.contributions import l01_htr3a as shared
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SerotoninAB(shared.SerotoninChannel):
    source = (
        "Assume a 1 T assembly scale per 3 A and 2 B. Match homomer "
        "opening at 3 U agonist and retain desensitization and recovery "
        "times. Choose a twofold effective Na passage gain only to "
        "represent direction, as conductance alone does not set flux. "
        "Stable precursor pulse with no renewal."
    )
    beta: Stock = reads_amount(U)
    assembly = parameter(1 / (6 * U * T), nonnegative=True)
    activation = parameter(1 / (3 * U * T), nonnegative=True)
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    _a = shared.SerotoninChannel
    assemble = cycle(rate=assembly * _a.subunit * beta,
                     per_cycle=[spend(3, _a.subunit), spend(2, beta), form(1, _a.pentamer)],
                     publish_extent=True)
    open_channel = cycle(rate=activation * _a.closed * _a.agonist,
                         per_cycle=[move(1, _a.closed, _a.conducting), spend(1, _a.agonist)])
    reset = cycle(rate=_a.recovery * _a.inactive,
                  per_cycle=[move(1, _a.inactive, _a.closed), form(1, _a.agonist)])
    influx = cycle(rate=permeability * _a.conducting * _a.outside,
                   per_cycle=[move(1, _a.outside, _a.inside)], publish_extent=True)


beta, er, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "htr3ab_" + state, U)
    for state in ("free_b", "pentamer", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
gate = SerotoninAB(subunit=shared.subunit, beta=beta, pentamer=er, closed=closed,
                   agonist=shared.agonist, conducting=opened, inactive=inactive,
                   outside=shared.sodium_out, inside=shared.sodium_in)
export = shared.coat.Budding(cargo=er, capacity=shared.coat.free, loaded=loaded,
                             outbound=outbound, arrived=golgi).named("htr3ab_export")
delivery = shared.coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("htr3ab_delivery")
parts: tuple[Component, ...] = (gate, export, delivery)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (beta, er, loaded, outbound, golgi, closed, opened, inactive)
}

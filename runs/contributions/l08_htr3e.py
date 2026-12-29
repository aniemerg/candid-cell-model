"""A5X5Y0. PMID 17392525 supports human 5-HT3E coassembly with
5-HT3A and serotonin-dependent Ca influx in HEK293 cells. Choose
four A and one E per pentamer as an explicit scenario with three
A-A interfaces. Exact occupancy and ion selectivity are unresolved.

At fixed A and serotonin compare standalone A channel delivery and
PMCA export after adding E. Count three agonists per open or inactive
heteromer, four A and one E throughout delivery. One inward Ca transfer
depletes the shared bath. Na and Ca flows are independent tracers.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l01_htr3a as shared
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SerotoninAE(shared.SerotoninChannel):
    source = (
        "Assume one T assembly at 4 U A and 1 U E. Allow both assembly "
        "routes at these levels with 2/T A access. Borrow homomer "
        "gating, ligand and Na passage rules and GluN1 calcium scale. "
        "One stable cohort, fixed inward drive, no protein renewal."
    )
    accessory: Stock = reads_amount(U)
    external_ca: Stock = reads_amount(U)
    internal_ca: Stock = reads_amount(U)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=assembly * shared.SerotoninChannel.subunit * accessory,
        per_cycle=[spend(4, shared.SerotoninChannel.subunit), spend(1, accessory),
                   form(1, shared.SerotoninChannel.pentamer)],
        publish_extent=True,
    )
    entry = flow(source=external_ca, target=internal_ca,
                 rate=conductance * shared.SerotoninChannel.conducting * external_ca,
                 publish_total=True)


accessory, er, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "htr3ae_" + state, U)
    for state in ("free_e", "pentamer", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
gate = SerotoninAE(subunit=shared.subunit, accessory=accessory, pentamer=er, closed=closed,
                   agonist=shared.agonist, conducting=opened, inactive=inactive,
                   outside=shared.sodium_out, inside=shared.sodium_in, external_ca=bath, internal_ca=calcium)
export = shared.coat.Budding(cargo=er, capacity=shared.coat.free, loaded=loaded,
                             outbound=outbound, arrived=golgi).named("htr3ae_export")
delivery = shared.coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("htr3ae_delivery")
parts: tuple[Component, ...] = (
    gate, export, delivery, Access(pool=shared.subunit).named("htr3a_subunit_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (accessory, er, loaded, outbound, golgi, closed, opened, inactive)
}

"""Optional serotonin-gated sodium tracer with limiting COPII export.

Add five subunit U per possible pentamer and three agonist U per fully
occupied channel. Include active and desensitized states in ligand balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SerotoninChannel(Component):
    source = (
        "P46098 rows 273686-8 IDA. PMID 19720021 single-channel kinetic "
        "model supports three agonists for full activation of homomeric "
        "5-HT3A. Use average throughput for pentamer assembly, cubic "
        "low-occupancy opening with 1/T hazard at 3 U serotonin. Lump "
        "bursts, retain agonist during desensitization. Borrow l01_kainate "
        "residence scales and sodium-only tracer, without claiming real "
        "conductance, voltage or subsecond kinetics."
    )
    subunit: Stock = reads_amount(U)
    pentamer: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    agonist: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (27 * U * U * U * T), nonnegative=True)
    desensitization = parameter(4 / T, nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=0.2 * assembly * subunit,
                     per_cycle=[spend(5, subunit), form(1, pentamer)])
    open_channel = cycle(rate=activation * closed * agonist * agonist * agonist,
                         per_cycle=[spend(1, closed), spend(3, agonist), form(1, conducting)])
    desensitize = flow(source=conducting, target=inactive, rate=desensitization * conducting)
    reset = cycle(rate=recovery * inactive,
                  per_cycle=[spend(1, inactive), form(1, closed), form(3, agonist)])
    influx = flow(source=outside, target=inside, rate=permeability * conducting * outside,
                  publish_total=True)


agonist = cell.stock(cytosol, "external_serotonin", U)
subunit, er, loaded, outbound, golgi, closed, conducting, inactive = (
    cell.stock(cytosol, "htr3a_" + stage, U)
    for stage in ("subunit", "pentamer", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
gate = SerotoninChannel(subunit=subunit, pentamer=er, closed=closed, agonist=agonist,
                        conducting=conducting, inactive=inactive, outside=sodium_out, inside=sodium_in)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=golgi).named("htr3a_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("htr3a_delivery")
parts: tuple[Component, ...] = (gate, export, delivery)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (agonist, subunit, er, loaded, outbound, golgi, closed, conducting, inactive)
}

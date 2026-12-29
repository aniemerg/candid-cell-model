"""Follow a Nav1.7 cohort from auxiliary recruitment to Na/K pump load.

CPX-8678 Identifiers and Complex properties, inferred by paralogy
(ECO:0005546). One disulfide-linked SCN9A-SCN4B pair plus one SCN1B
per trimer. Assume preformed pairs and assembly before COPII exit.
Count only channels of this composition. Unpaired pore currents, turnover
and voltage dynamics are outside this pulse. ER, Golgi and surface use the
cytosol stage convention of l11_copii.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Nav17Pulse(Component):
    source = (
        "PMC6763856 reports beta1-dependent acceleration of Nav1.7 "
        "inactivation in expression studies. Approximate one sustained "
        "depolarizing window with fixed inward drive and no recovery. "
        "Use illustrative 1 T assembly and opening scales at unit inputs "
        "and faster 0.25 T conducting lifetime. No conversion from ms. "
        "At 3 U external sodium and 1 U open channels request 0.3 U/T "
        "to match three ions per 0.1 U/T reference Na/K pump flux."
    )
    pair: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    stimulus = parameter(1 / T, nonnegative=True)
    inactivation = parameter(4 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=recruitment * pair * auxiliary,
        per_cycle=[spend(1, pair), spend(1, auxiliary), form(1, assembled)],
        publish_extent=True,
    )
    activate = flow(source=ready, target=conducting, rate=stimulus * ready)
    inactivate = flow(source=conducting, target=inactive, rate=inactivation * conducting)
    influx = flow(source=outside, target=inside, rate=permeability * conducting * outside,
                  publish_total=True)


pair = cell.stock(cytosol, "er_scn9a_scn4b_pair", U)
auxiliary = cell.stock(cytosol, "nav17_reserved_scn1b", U)
assembled = cell.stock(cytosol, "er_nav17_8678", U)
loaded = cell.stock(cytosol, "copii_nav17_8678", U)
outbound = cell.stock(cytosol, "outbound_nav17_8678", U)
golgi = cell.stock(cytosol, "golgi_nav17_8678", U)
ready = cell.stock(cytosol, "ready_nav17_8678", U)
conducting = cell.stock(cytosol, "open_nav17_8678", U)
inactive = cell.stock(cytosol, "inactive_nav17_8678", U)
export = coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("nav17_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=ready).named("nav17_surface")
pulse = Nav17Pulse(pair=pair, auxiliary=auxiliary, assembled=assembled, ready=ready,
                   conducting=conducting, inactive=inactive, outside=sodium_out, inside=sodium_in)
parts: tuple[Component, ...] = (pulse, export, delivery)
# Supply a paired cohort to compare sodium pump extent with or without
# surface dispatch. Every stage after assembly retains one pair and beta1.
start: dict[Stock, Quantity] = {
    pair: 0 * U, auxiliary: 1 * U, assembled: 0 * U, loaded: 0 * U, outbound: 0 * U,
    golgi: 0 * U, ready: 0 * U, conducting: 0 * U, inactive: 0 * U,
}

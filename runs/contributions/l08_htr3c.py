"""Q8WXA8 RHEA:29671. PMID 17392525 HEK293 coexpression
showed lower serotonin efficacy for A/C than for A/D and A/E.
Represent this by slower surface arrival during a short pulse,
a hypothesis distinct from a measured single-pore conductance.
Assume four A and one C per pentamer, three ligands in open and
inactive states, and no turnover during the assembly window.

Vary C against D at fixed A. Compare serotonin capture and calcium
recovery. Include retained Golgi pentamers in the subunit balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions import l01_htr3a as shared
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_htr3e import SerotoninAE
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SerotoninAC(SerotoninAE):
    source = (
        "Borrow A/E assembly at 1 U/T for four A and one C, and "
        "the same three-site gating, Na and Ca passage under inward "
        "drive. Compare occupancy without assuming distinct kinetics."
    )


class SlowerDelivery(shared.coat.SurfaceDelivery):
    source = "Assume twice the standard COPII route post-Golgi delay, 4 T versus 2 T."
    arrival = parameter(0.25 / T, nonnegative=True)
    expose = flow(source=shared.coat.SurfaceDelivery.arrived, target=shared.coat.SurfaceDelivery.exposed,
                  rate=arrival * shared.coat.SurfaceDelivery.arrived, publish_total=True)


accessory, er, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "htr3ac_" + state, U)
    for state in ("free_c", "pentamer", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
gate = SerotoninAC(subunit=shared.subunit, accessory=accessory, pentamer=er, closed=closed,
                   agonist=shared.agonist, conducting=opened, inactive=inactive,
                   outside=shared.sodium_out, inside=shared.sodium_in,
                   external_ca=bath, internal_ca=calcium)
parts: tuple[Component, ...] = (
    gate,
    shared.coat.Budding(cargo=er, capacity=shared.coat.free, loaded=loaded,
                        outbound=outbound, arrived=golgi).named("htr3ac_export"),
    SlowerDelivery(arrived=golgi, exposed=closed).named("htr3ac_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (accessory, er, loaded, outbound, golgi, closed, opened, inactive)
}

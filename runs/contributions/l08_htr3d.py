"""Q70Z44 PMID 17392525, HEK293 coassembly and serotonin-evoked
calcium signals support A/D receptors. Assume four A and one D
as for the A/E pulse, without estimating surface fraction or
single-channel efficacy from the whole-cell signal.

Compare A/E assembly and PMCA recovery at fixed A, E and serotonin
with extra D chains. Count four A and one D per assembled particle,
three agonists in open and inactive states, and one coat slot per
loaded vesicle before release. No synthesis over this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l01_htr3a as shared
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_htr3e import SerotoninAE
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SerotoninAD(SerotoninAE):
    source = (
        "Borrow A/E assembly at 1 U/T for four A and one D, and "
        "the same three-site gating, Na and Ca passage under inward "
        "drive. Compare occupancy without assuming distinct kinetics."
    )


accessory, er, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "htr3ad_" + state, U)
    for state in ("free_d", "pentamer", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
gate = SerotoninAD(subunit=shared.subunit, accessory=accessory, pentamer=er, closed=closed,
                   agonist=shared.agonist, conducting=opened, inactive=inactive,
                   outside=shared.sodium_out, inside=shared.sodium_in,
                   external_ca=bath, internal_ca=calcium)
parts: tuple[Component, ...] = (
    gate,
    shared.coat.Budding(cargo=er, capacity=shared.coat.free, loaded=loaded,
                        outbound=outbound, arrived=golgi).named("htr3ad_export"),
    shared.coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("htr3ad_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (accessory, er, loaded, outbound, golgi, closed, opened, inactive)
}

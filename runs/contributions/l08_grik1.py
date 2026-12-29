"""P39086 RHEA:29671. doi:10.1152/physrev.2001.81.3.971
on GluR5 Q/R editing and divalent permeability. Restrict the
existing GluK1 pulse to Q-form chains. No editing fraction inferred.
Compare CPX-8634 production and PMCA demand at varying GluK1 supply.

Borrow the GluK2 homomer dimer-of-dimers assembly, COPII delivery,
glutamate gating, Na flux and desensitization rates. In the GluK1
balance count two chains per pair, four from ER tetramer onward and
one per competing mixed receptor. Hold inward ion drive fixed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_grik2 import GluK2Homomer
from runs.contributions.l06_gluk import k1, glutamate
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GluK1Calcium(Component):
    source = (
        "Assume 0.025/T external calcium transfer per U open receptors "
        "as in low-occupancy GluA1. No measured current ratio implied."
    )
    opened: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    permeability = parameter(0.025 / (U * T), nonnegative=True)
    entry = flow(source=outside, target=inside, rate=permeability * opened * outside,
                 publish_total=True)


pair, er, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "gluk1q_" + stage, U)
    for stage in ("pair", "er", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
route = GluK2Homomer(chain=k1, pair=pair, assembled=er, closed=closed, opened=opened,
                      inactive=inactive, ligand=glutamate, outside=sodium_out,
                      inside=sodium_in).named("gluk1q")
parts: tuple[Component, ...] = (
    route, GluK1Calcium(opened=opened, outside=bath, inside=calcium),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("grik1_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("grik1_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pair, er, loaded, outbound, golgi, closed, opened, inactive)
}

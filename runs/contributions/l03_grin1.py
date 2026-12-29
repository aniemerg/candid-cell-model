"""Q05586 371713-24 (IDA), PDB 6IRA, human GluN1/GluN2A with
glutamate and glycine at pH 7.8. Assume two heterodimers per receptor,
two independent sites per ligand and rapid equilibration without appreciable
ligand depletion. Hold voltage permissive for relief of Mg block. Follow
only the calcium component under inward drive. Cytosolic pumps and calcium
sensors read the resulting stock.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_eaat2 import outside
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NMDAActivation(Component):
    source = (
        "Q05586. Borrow GluK2/4 pairing and delivery scales. Assume unit "
        "half-occupancy amounts for each ligand, 2/T opening at saturation, "
        "1 T mean open lifetime and one tenth of Cav1.2 Ca throughput."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    shut: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    completion = parameter(0.25 / (U * T), nonnegative=True)
    opening = parameter(2 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _both = glutamate / (glutamate + 1 * U) * glycine / (glycine + 1 * U)
    pair = cycle(rate=binding * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, dimer)])
    assemble = cycle(rate=completion * dimer * dimer, per_cycle=[spend(2, dimer), form(1, channel)])
    gate = flow(source=shut, target=conducting, rate=opening * shut * _both * _both)
    close = flow(source=conducting, target=shut, rate=closure * conducting)
    entry = flow(source=external, target=internal, rate=permeability * conducting * external,
                 publish_total=True)


one = cell.stock(cytosol, "er_grin1", U)
two = cell.stock(cytosol, "er_grin2a", U)
glycine = cell.stock(cytosol, "glycine_outside", U)
pair, er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "glun12a_" + name, U)
    for name in ("pair", "er", "loaded", "outbound", "golgi", "closed", "open")
)
activation = NMDAActivation(first=one, second=two, dimer=pair, channel=er, shut=closed,
                            conducting=opened, glutamate=outside, glycine=glycine,
                            external=bath, internal=calcium)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("grin12a_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("grin12a_delivery")
# GluN1 is obligatory for every NMDA receptor, so the GluN2A pairing here and
# the GluN2D (l08_grin2d) and GluN2B (l11b_glun2b_assembly) pairings all draw
# on it. Its single allocation policy is grin1_pairing_access, declared in
# l08_grin2d; no second one belongs here.
parts: tuple[Component, ...] = (
    activation, export, delivery,
    # Completion of a GluN2A receptor here and the cross-pairing of
    # l11b_glun2a2c_triheteromer both draw on the GluN1:GluN2A heterodimer.
    Access(pool=pair).named("glun12a_pair_access"),
)
# Optional stable subunit and coagonist pulses. Vary GluN1 at fixed GluN2A.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (one, two, glycine, pair, er, loaded, outbound, golgi, closed, opened)
}

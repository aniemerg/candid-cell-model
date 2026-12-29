"""CPX-8524 Q13003(4), orthology. Use l06_gluk's monomer and
buffered external glutamate. PMID 20007474, outside-out recordings
and kinetic modeling: partially liganded GluK3 readily desensitizes.
Represent competition between activation and early desensitization,
without assigning microscopic ligand counts or converting ms to T.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l06_gluk import k3, glutamate
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GluK3Homomer(Component):
    source = (
        "Lump folding of pregrouped subunits, 1 T per cohort as in "
        "l06_gluk. Share with heteromers. One coat slot per tetramer."
    )
    subunit: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    access = share(subunit, capacity=capacity * subunit, grant=proportional)
    folding = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=folding * subunit / 4,
                     per_cycle=[spend(4, subunit), form(1, receptor)])


class GluK3Response(Component):
    source = (
        "First-order ligand dependence for partial binding and quadratic "
        "for opening. Assume equal requests at 2 U drive, recovery slower "
        "than closure. Borrow l06_gluk Na permeability under inward drive. "
        "No voltage feedback, spermine or other ions."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    ceiling = parameter(10 / T, nonnegative=True)
    access = share(ready, capacity=ceiling * ready, grant=proportional)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    inactivation = parameter(2 / (U * T), nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    activate = flow(source=ready, target=opened, rate=activation * ligand * ligand * ready)
    desensitize = flow(source=ready, target=refractory, rate=inactivation * ligand * ready)
    close = flow(source=opened, target=ready, rate=closure * opened)
    recover = flow(source=refractory, target=ready, rate=recovery * refractory)
    influx = flow(source=bath, target=inside, rate=permeability * opened * bath, publish_total=True)


er, loaded, outbound, golgi, ready, opened, refractory = (
    cell.stock(cytosol, "cpx8524_" + s, U)
    for s in ("er", "loaded", "outbound", "golgi", "ready", "open", "refractory")
)
assembly = GluK3Homomer(subunit=k3, receptor=er)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("cpx8524_export")
dispatch = coat.SurfaceDelivery(arrived=golgi, exposed=ready).named("cpx8524_dispatch")
gate = GluK3Response(ready=ready, opened=opened, refractory=refractory,
                     ligand=glutamate, bath=sodium_out, inside=sodium_in)
parts: tuple[Component, ...] = (assembly, export, dispatch, gate)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, golgi, ready, opened, refractory)}

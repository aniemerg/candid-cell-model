"""Q6Y2X3 497489 (IEA). D1 receptor transport study, Nature Cell Biology
ncb0501_492, reports ER retention with either excess or sequestration of
DRiP78. Hypothesis: DNAJC14 binding helps a newly made receptor mature,
but rebinding competes with coat capture. Count one carrier per receptor.
No ligand signaling. Use cytosol-indexed ER stages as in l11_copii.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class D1Maturation(Component):
    source = (
        "Assume a stable chaperone cohort with 1 T residence. Match "
        "recapture and coat binding at equal capacity, and allow slow "
        "independent maturation at a tenth of assisted release. "
        "Synthetic throughput limit for simultaneous exit requests."
    )
    carrier: Stock = reads_amount(U)
    new: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    independent = parameter(0.1 / T, nonnegative=True)
    recapture = parameter(0.9 / (U * T), nonnegative=True)
    ceiling = parameter(4 * U / T, nonnegative=True)
    allocation = share(ready, capacity=ceiling, grant=proportional)
    capture = cycle(rate=binding * new * carrier,
                    per_cycle=[spend(1, new), spend(1, carrier), form(1, held)])
    bypass = flow(source=new, target=ready, rate=independent * new)
    mature = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, ready), form(1, carrier)])
    rebind = cycle(rate=recapture * ready * carrier,
                   per_cycle=[spend(1, ready), spend(1, carrier), form(1, held)], publish_extent=True)


carrier = cell.stock(cytosol, "er_dnajc14", U)
new, held, ready, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, "drd1_" + stage, U) for stage in
    ("new", "held", "ready", "copii", "outbound", "golgi", "surface")
)
route = D1Maturation(carrier=carrier, new=new, held=held, ready=ready)
export = coat.Budding(cargo=ready, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("drd1_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("drd1_delivery")
parts: tuple[Component, ...] = (route, export, delivery)
# Unit carrier capacity awaits an optional new receptor pulse.
start: dict[Stock, Quantity] = {
    carrier: 1 * U, new: 0 * U, held: 0 * U, ready: 0 * U,
    loaded: 0 * U, outbound: 0 * U, golgi: 0 * U, surface: 0 * U,
}

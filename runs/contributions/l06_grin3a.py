"""Compare glycine pulses with and without glutamate at fixed GluN1
and GluN2A. Vary GluN3A, track conventional channel delivery and
the calcium available to pumps. Count one of each subunit per pair
and two of each per assembled channel through all COPII and gate states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l03_grin1 import one, glycine, bath, calcium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExcitatoryGlycineChannel(Component):
    source = (
        "Q8TCU5 RHEA:29671, PMID 38598639 GluN1-3A alternating tetramer "
        "and glycine-dependent desensitization. Borrow GluN1-2A assembly, "
        "delivery and opening scales. Assume rapid nondepleting glycine "
        "occupancy at two activating sites and one effective desensitizing "
        "step at twice the closure scale. Assume 2 T recovery upon washout. "
        "Follow only inward calcium, illustrating low permeability with "
        "one tenth of GluN1-2A conductance under equal drive."
    )
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    shut: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    completion = parameter(0.25 / (U * T), nonnegative=True)
    opening = parameter(2 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    fatigue = parameter(2 / T, nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.01 / (U * T), nonnegative=True)
    _fraction = gly / (gly + 1 * U)
    pair = cycle(rate=binding * first * third,
                 per_cycle=[spend(1, first), spend(1, third), form(1, dimer)])
    assemble = cycle(rate=completion * dimer * dimer, per_cycle=[spend(2, dimer), form(1, channel)])
    gate = flow(source=shut, target=conducting, rate=opening * shut * _fraction * _fraction)
    close = flow(source=conducting, target=shut, rate=closure * conducting)
    desensitize = flow(source=conducting, target=refractory, rate=fatigue * conducting * _fraction)
    recover = flow(source=refractory, target=shut, rate=recovery * refractory * (1 * U) / (1 * U + gly))
    entry = flow(source=external, target=internal, rate=permeability * conducting * external,
                 publish_total=True)


three = cell.stock(cytosol, "er_grin3a", U)
states = tuple(cell.stock(cytosol, "glun13a_" + name, U)
               for name in ("pair", "er", "loaded", "outbound", "golgi", "closed", "open", "refractory"))
pair, er, loaded, outbound, golgi, closed, opened, refractory = states
parts: tuple[Component, ...] = (
    ExcitatoryGlycineChannel(first=one, third=three, dimer=pair, channel=er, shut=closed,
                             conducting=opened, refractory=refractory, gly=glycine,
                             external=bath, internal=calcium),
    Access(pool=one).named("er_grin1_access"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("grin13a_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("grin13a_delivery"),
)
# Stable optional subunit cohort on the GluN1 assembly timescale.
start: dict[Stock, Quantity] = {s: 0 * U for s in (three, *states)}

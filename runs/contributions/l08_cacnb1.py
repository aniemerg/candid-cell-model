"""Q02641. PMID 27580036 resolves rabbit skeletal CaV1.1.
Transfer a 1:1:1:1 alpha1S, beta1a, gamma1, alpha2delta1 cohort
to human muscle. Model this alternative to l03_cav11 alpha2delta2.
Assume beta1-associated core trafficking can precede final coupling
to mature alpha2delta1 in the Golgi. Keep surface cohorts distinct.

Vary beta1 at fixed alpha2delta1 maturation. Compare COPII use,
RyR1 availability and SERCA return. Each core retains beta1 through
inactivation and gains one processed pair at completion. Track bath
Ca uptake separately from store Ca release. Stable channel proteins
during the pulse. No cardiac activation inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions import l03_cav11 as muscle
from runs.contributions.l01_cacnb2 import auxiliary
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkeletalCore(Component):
    source = (
        "Split the skeletal unit-input assembly law into a 1 T core "
        "formation and 1 T Golgi completion at unit partners. Borrow "
        "the CPX-8740 pulse kinetics without assuming equal native "
        "abundances. Ignore intermediate dissociation."
    )
    pore: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * pore * beta * gamma,
                     per_cycle=[move(1, pore, core), spend(1, beta), spend(1, gamma)])
    finish = cycle(rate=pairing * delivered * auxiliary,
                   per_cycle=[move(1, delivered, complete), spend(1, auxiliary)], publish_extent=True)


class DeltaOneSensor(Component):
    source = (
        "Assume fourfold faster sensor movement than pore opening. Use "
        "l03_cav11 for all recruited RyR1 release and termination. RyR1 activation is independent "
        "of Ca influx. The implicit voltage clamp supports inward current."
    )
    shut: Stock = reads_amount(U)
    triggered: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    releasing: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    sensing = parameter(2 / T, nonnegative=True)
    opening = parameter(0.5 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    entry = parameter(0.5 / (U * T), nonnegative=True)
    coupling = parameter(2 / (U * T), nonnegative=True)
    sense = flow(source=shut, target=triggered, rate=sensing * shut)
    activate = flow(source=triggered, target=conducting, rate=opening * triggered)
    close = flow(source=conducting, target=inactive, rate=closure * conducting)
    influx = flow(source=outside, target=inside, rate=entry * conducting * outside, publish_total=True)
    recruit = flow(source=available, target=releasing, rate=coupling * (triggered + conducting) * available)


core, loaded, outbound, golgi, complete, shut, triggered, opened, inactive = states = tuple(
    cell.stock(cytosol, "cav11_d1_" + name, U) for name in (
        "core", "loaded", "outbound", "golgi", "complete", "shut", "triggered", "open", "inactive",
    )
)
parts: tuple[Component, ...] = (
    SkeletalCore(pore=muscle.pore, beta=muscle.beta, gamma=muscle.gamma, core=core,
                 delivered=golgi, auxiliary=auxiliary, complete=complete),
    Access(pool=muscle.pore).named("skeletal_alpha1s_access"),
    Access(pool=muscle.beta).named("skeletal_beta1_access"),
    Access(pool=muscle.gamma).named("skeletal_gamma1_access"),
    muscle.coat.Budding(cargo=core, capacity=muscle.coat.free, loaded=loaded,
                        outbound=outbound, arrived=golgi).named("cav11_d1_export"),
    muscle.coat.SurfaceDelivery(arrived=complete, exposed=shut).named("cav11_d1_delivery"),
    DeltaOneSensor(
        shut=shut, triggered=triggered, conducting=opened, inactive=inactive,
        available=muscle.ready, releasing=muscle.releasing,
        outside=muscle.bath, inside=muscle.calcium,
    ).named("cav11_d1_activation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

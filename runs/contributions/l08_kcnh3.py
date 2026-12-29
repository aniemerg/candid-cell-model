"""Human KCNH3 Q9ULD8 RHEA:29463. PMID 10455180 reports
rapid activation followed by inactivation at stronger depolarization.
Use a clamped potential represented by b = exp(F Vm/RT). Consider a
finite neuronal cohort only. Compare early and late K supply to the
pump at b=1 and b=4 with the same K distribution. Count tetramers
across three states and potassium across both sides. No renewal.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElkTwo(Component):
    source = (
        "Assume opening odds b and inactivation odds (b/3)^2, "
        "with effective relaxation 4/T in both steps. Use equal "
        "volumes and normalized K drive with Kv11.3 permeability. "
        "Voltage scales and timing are illustrative."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    bias = parameter(4, within=(0.001, 100))
    speed = parameter(4 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _b2 = bias * bias
    activate = flow(source=ready, target=opened, rate=speed * ready * bias / (1 + bias))
    close = flow(source=opened, target=ready, rate=speed * opened / (1 + bias))
    inactivate = flow(source=opened, target=inactive, rate=speed * opened * _b2 / (9 + _b2))
    recover = flow(source=inactive, target=opened, rate=speed * inactive * 9 / (9 + _b2))
    _scale = permeability * opened / (1 + bias)
    outward = flow(source=inside, target=outside, rate=_scale * downhill.of(bias * inside, outside),
                   publish_total=True)
    inward = flow(source=outside, target=inside, rate=_scale * downhill.of(outside, bias * inside),
                  publish_total=True)


ready, opened, inactive = (
    cell.stock(cytosol, "surface_kcnh3_" + state, U) for state in ("ready", "open", "inactive")
)
route = ElkTwo(ready=ready, opened=opened, inactive=inactive, inside=potassium_in, outside=potassium_out)


class GateAccess(Component):
    source = "Allow the full 4/T closing plus 4/T inactivation envelope."
    pool: Stock = reads_amount(U)
    ceiling = parameter(8 / T, nonnegative=True)
    sharing = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (route, GateAccess(pool=opened).named("kcnh3_open_access"))
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U, inactive: 0 * U}

"""Q01668 RHEA:29671. PMC6674762, recombinant CaV1.3
calcium-dependent inactivation in HEK293. Use a CaM-permissive
cohort without competing calcium binding proteins. Assume beta2
and alpha2delta1 partners shared with CaV1.2. Pulse folded
subunits and set a positive opening hazard to mimic depolarization.

Compare CaV1.2 assembly, free calcium and PMCA demand. Count all
stages after folding in beta totals, and from completion onward
in alpha2delta1 totals. Keep calcium conserved across bath and cell.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cacnb2 import beta2, auxiliary
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_cavassembly import CavAssembly
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cav13Pulse(Component):
    source = (
        "Approximate local Ca by the shared free pool, assuming rapid "
        "CaM gating with 0.5 U midpoint. Assume closure hazard rises "
        "from 0.5 to 1.5/T around the CaV1.2 reference. Single pulse, "
        "no recovery. Assume 1/T bath depletion at unit open channels."
    )
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    feedback = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    influx = flow(source=external, target=internal, rate=permeability * opened * external,
                  publish_total=True)
    close = flow(source=opened, target=inactive,
                 rate=opened * (basal + feedback * internal / (half + internal)))


pore, folded, assembled, surface, opened, inactive = (
    cell.stock(cytosol, "cav13_" + stage, U) for stage in (
        "cacna1d", "beta2", "beta2_d1", "surface", "open", "inactive",
    )
)
assembly = CavAssembly(pore=pore, beta=beta2, auxiliary=auxiliary, folded=folded,
                       assembled=assembled, surface=surface, conducting=opened).named("cav13_assembly")
route = Cav13Pulse(opened=opened, inactive=inactive, external=bath, internal=calcium)
# The shared beta2 allocation policy moved to l01_cacnb2, which declares
# and starts that pool; this file is one of its users and keeps no policy.
parts: tuple[Component, ...] = (assembly, route)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pore, folded, assembled, surface, opened, inactive)
}

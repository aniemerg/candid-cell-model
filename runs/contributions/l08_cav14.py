"""O60840 isoform 1 RHEA:29671. PMC10074810, tsA-201 cells
expressing CaV1.4 with alpha2delta4 and beta2i retained about
78% of calcium current after 5 s. Normalize that interval to
one local pulse T only for the inactivation hazard, -ln(0.78)
approximately 0.25. Treat available beta2 as beta2i-compatible.
No conversion of other cellular times to seconds.

Seed folded chains and impose opening as in CaV1.2. Vary partner
availability and compare PMCA demand. Each completed, delivered,
open and inactive channel retains beta2 and alpha2delta4. Include
folded intermediates in the beta2 total. Omit recovery and turnover
during this single depolarization.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cacnb2 import beta2
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_cavassembly import CavAssembly, auxiliary
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetinalPulse(Component):
    source = (
        "Assume first-order inactivation without calcium feedback, "
        "using relative current at fixed drive as a survival proxy. "
        "Borrow CaV1.3 permeability, with finite bath depletion separate."
    )
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    inactivation = parameter(0.25 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    close = flow(source=opened, target=inactive, rate=inactivation * opened)
    conduct = flow(source=outside, target=inside, rate=permeability * opened * outside,
                   publish_total=True)


pore, folded, assembled, surface, opened, inactive = (
    cell.stock(cytosol, "cav14_" + stage, U) for stage in (
        "cacna1f", "beta2", "beta2_d4", "surface", "open", "inactive",
    )
)
assembly = CavAssembly(pore=pore, beta=beta2, auxiliary=auxiliary, folded=folded,
                       assembled=assembled, surface=surface, conducting=opened).named("cav14_assembly")
route = RetinalPulse(opened=opened, inactive=inactive, outside=bath, inside=calcium)
parts: tuple[Component, ...] = (assembly, route, Access(pool=auxiliary).named("cacna2d4_access"))
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pore, folded, assembled, surface, opened, inactive)
}

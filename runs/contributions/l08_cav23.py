"""Q15878 RHEA:29671. Human Cav2.3 with beta3 and alpha2delta1,
doi:10.1038/s41467-022-35026-6. Isolate that 1:1:1 assembly and
assume the pre-existing processed alpha2delta1 cohort is accessible.
Compare Cav1.3 completion and calcium return by PMCA at fixed partner
supply with and without Cav2.3, setting opening hazards for a pulse.

Count one beta3 in every state from folded onward and one alpha2delta1
from assembly onward. The shared allocation is in l03_cacng4. Keep
subunits stable over this pulse and track calcium from bath to cytosol.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cacnb2 import auxiliary
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_cavassembly import CavAssembly
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cav23Pulse(Component):
    source = (
        "Assume fixed depolarization during the opening window, inward "
        "drive and one inactivation opportunity. Borrow Cav1.2 bath "
        "permeability and 1 T conducting lifetime. No direct RyR coupling."
    )
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    influx = flow(source=external, target=internal, rate=permeability * opened * external,
                  publish_total=True)
    close = flow(source=opened, target=inactive, rate=closure * opened)


beta3 = cell.stock(cytosol, "available_cacnb3", U)
pore, folded, assembled, surface, opened, inactive = (
    cell.stock(cytosol, "cav23_" + state, U)
    for state in ("cacna1e", "beta3", "beta3_d1", "surface", "open", "inactive")
)
assembly = CavAssembly(pore=pore, beta=beta3, auxiliary=auxiliary, folded=folded,
                       assembled=assembled, surface=surface, conducting=opened).named("cav23_assembly")
route = Cav23Pulse(opened=opened, inactive=inactive, external=bath, internal=calcium)
parts: tuple[Component, ...] = (assembly, route)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (beta3, pore, folded, assembled, surface, opened, inactive)
}

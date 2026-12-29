"""P56373 PMID 27626375, human trimer structures with agonist
in open and desensitized states. RHEA:29671 for calcium direction.
Borrow P2X1 assembly, three-site activation, desensitization and Na
conductance, adding Ca entry and recovery of ligand-free receptors.

Compare PMCA demand and ENTPD access after equal extracellular ATP
pulses. Count three external ATP in each open or desensitized trimer
and three chains in all receptor states. No ATP hydrolysis by gating.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_p2rx1 import P2X1Pulse, atp
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class P2X3Recovery(Component):
    source = (
        "Assume recovery with intact ligand release takes ten times "
        "the borrowed 0.5 T open lifetime. Use inward Ca tracer "
        "coefficient one quarter of Na, without current calibration."
    )
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    recovery = parameter(0.2 / T, nonnegative=True)
    permeability = parameter(0.025 / (U * T), nonnegative=True)
    reset = cycle(rate=recovery * inactive,
                  per_cycle=[move(1, inactive, closed), form(3, ligand)], publish_extent=True)
    entry = flow(source=external, target=internal, rate=permeability * opened * external,
                 publish_total=True)


subunit, closed, opened, inactive = (
    cell.stock(cytosol, "p2x3_" + s, U) for s in ("subunit", "closed", "open", "desensitized")
)
pulse = P2X1Pulse(subunit=subunit, closed=closed, opened=opened, inactive=inactive,
                  atp=atp, outside=sodium_out, inside=sodium_in).named("p2x3_activation")
route = P2X3Recovery(opened=opened, inactive=inactive, closed=closed, ligand=atp,
                     external=bath, internal=calcium)
parts: tuple[Component, ...] = (pulse, route)
start: dict[Stock, Quantity] = {s: 0 * U for s in (subunit, closed, opened, inactive)}

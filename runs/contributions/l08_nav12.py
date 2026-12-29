"""Q99250 RHEA:34963. Conditional neuronal Nav1.2.
PMC8446326 supports human WT SCN2A with beta1 and beta2. Assume
one each in the tracked channel, excluding other conducting forms.
Use PMC3433175 Fig 3 comparative Nav1.2 late current 2.0% of peak,
transferring that fraction to this cohort as for Nav1.6.

Compare late Na/K pump demand on reallocating a fixed ER alpha pulse
between Nav1.2 and Nav1.6, with both auxiliaries and beta4 available.
Count each partner through all assembled states, including coat-bound
cargo. No protein renewal during this pulse. Sodium enters from the
existing bath under an imposed inward gradient.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l12_nav16 import NavPulse, beta1, coat, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Nav12Assembly(Component):
    source = "Adopt Nav1.6 effective assembly scale and use its finite beta1 allocation."
    pore: Stock = reads_amount(U)
    loose: Stock = reads_amount(U)
    covalent: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    form_channel = cycle(
        rate=assembly * pore * loose * covalent,
        per_cycle=[spend(1, pore), spend(1, loose), spend(1, covalent), form(1, complete)],
    )


class Nav12Pulse(NavPulse):
    source = "Match Nav1.6 gating times and peak permeability to isolate late current differences."
    persistence = parameter(0.02, within=(0, 1))
    admit = flow(source=NavPulse.outside, target=NavPulse.inside,
                 rate=NavPulse.permeability * (NavPulse.opened + persistence * NavPulse.late)
                 * NavPulse.outside, publish_total=True)


alpha = cell.stock(cytosol, "er_scn2a", U)
beta2 = cell.stock(cytosol, "er_scn2b", U)
trimer, loaded, outbound, golgi, ready, opened, late = (
    cell.stock(cytosol, "nav12_" + label, U)
    for label in ("er", "copii", "outbound", "golgi", "ready", "open", "late")
)
assembly = Nav12Assembly(pore=alpha, loose=beta1, covalent=beta2, complete=trimer)
export = coat.Budding(
    cargo=trimer, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("nav12_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=ready).named("nav12_delivery")
pulse = Nav12Pulse(ready=ready, opened=opened, late=late, outside=sodium_out, inside=sodium_in)
parts: tuple[Component, ...] = (assembly, export, delivery, pulse)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha, beta2, trimer, loaded, outbound, golgi, ready, opened, late)
}

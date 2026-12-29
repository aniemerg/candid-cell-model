"""Optional Nav1.6 cohort delivered through the shared COPII pathway.

CPX-8674 roster (ECO:0005546): Q9UQD0, Q07699 and Q8IWT1 once each.
Count assembly of this variant only. No claim that isolated SCN8A cannot
conduct. Track subunit pulses without protein renewal or disassembly.
One assembled trimer uses one effective coat slot as in l11_copii.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l11_copii as coat
from runs.contributions.l05_nav19 import beta4
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NavAssembly(Component):
    source = (
        "CPX-8674 Complex properties. Pool disulfide formation and noncovalent "
        "association into a single step. Assume one T at unit partners with "
        "auxiliary subunit availability capped at twice this rate."
    )
    pore: Stock = reads_amount(U)
    loose: Stock = reads_amount(U)
    covalent: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    noncovalent_access = share(loose, capacity=ceiling * loose, grant=proportional)
    covalent_access = share(covalent, capacity=ceiling * covalent, grant=proportional)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    form_channel = cycle(
        rate=assembly * pore * loose * covalent,
        per_cycle=[spend(1, pore), spend(1, loose), spend(1, covalent), form(1, complete)],
    )


class NavPulse(Component):
    source = (
        "PMC3433175 Fig 3: recombinant Nav1.6 late current at 16-18 ms, "
        "12.3% of peak on average. Borrow relative current as an effective "
        "conducting fraction after fast inactivation. Transfer to this "
        "auxiliary combination is hypothetical. Assume a maintained opening "
        "drive and inward gradient, faster gating than delivery, and no "
        "recovery over this pulse. No voltage or ms-to-T calibration."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    activation = parameter(2 / T, nonnegative=True)
    inactivation = parameter(4 / T, nonnegative=True)
    persistence = parameter(0.123, nonnegative=True)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    activate = flow(source=ready, target=opened, rate=activation * ready)
    relax = flow(source=opened, target=late, rate=inactivation * opened)
    admit = flow(source=outside, target=inside,
                 rate=permeability * (opened + persistence * late) * outside, publish_total=True)


alpha = cell.stock(cytosol, "er_scn8a", U)
# Mobile ER cohort distinct from l02_nav17 pre-reserved SCN1B.
beta1 = cell.stock(cytosol, "er_scn1b", U)
trimer, loaded, outbound, golgi, ready, opened, late = (
    cell.stock(cytosol, "nav16_" + label, U)
    for label in ("er", "copii", "outbound", "golgi", "ready", "open", "late")
)
assembly = NavAssembly(pore=alpha, loose=beta1, covalent=beta4, complete=trimer)
export = coat.Budding(
    cargo=trimer, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("nav16_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=ready).named("nav16_delivery")
pulse = NavPulse(ready=ready, opened=opened, late=late, outside=sodium_out, inside=sodium_in)
parts: tuple[Component, ...] = (assembly, export, delivery, pulse)
# Add all three subunits for the expressing context. Sodium demand uses
# the l10_nak allocation and pump, with no independent ATP debit.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha, beta1, trimer, loaded, outbound, golgi, ready, opened, late)
}

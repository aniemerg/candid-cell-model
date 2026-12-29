"""Optional rod pulse using the SPATA7-dependent outer-segment cohort.

P08100 rows 139504, 139509 (ISS), 139511 (IMP). PMC3390202 discusses
retinal isomerization and the activated receptor/transducin complex.
Model a single light exposure with one 11-cis retinal per opsin.
Keep the isomerized chromophore with the inactive pigment at termination.
Do not equate unspecified cytosolic retinal with delivered 11-cis retinal.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_spata7 import outer
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell


class RodPigmentPulse(Component):
    source = (
        "Assume a stable dedicated transducin cohort with immediate "
        "reassociation after GTP hydrolysis. Count alpha units with GDP "
        "or GTP bound. Treat free nucleotides as rapidly equilibrating "
        "with cytosol, competing with retinal cyclase. Borrow ADRB2 "
        "exchange and hydrolysis scales. Assume 1 T activation and decay "
        "under fixed light, with no retinoid recycling in this window."
    )
    opsin: Stock = reads_amount(U)
    retinal: Stock = reads_amount(U)
    dark: Stock = reads_amount(U)
    excited: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    light = parameter(1 / T, nonnegative=True)
    decay = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * opsin * retinal,
                 per_cycle=[spend(1, opsin), spend(1, retinal), form(1, dark)])
    isomerize = flow(source=dark, target=excited, rate=light * dark)
    quench = flow(source=excited, target=inactive, rate=decay * excited)
    exchange = cycle(rate=activation * excited * trimer * donor,
                     per_cycle=[move(1, trimer, active), move(1, donor, released)], publish_extent=True)
    reset = cycle(rate=hydrolysis * active, per_cycle=[move(1, active, trimer), form(1, pi)])


retinal, dark, excited, inactive, trimer, active = (
    cell.stock(cilium, "rod_" + name, U)
    for name in ("11_cis_retinal", "rhodopsin", "metarhodopsin_ii", "quenched", "gt_gdp", "gt_gtp")
)
pulse = RodPigmentPulse(opsin=outer, retinal=retinal, dark=dark, excited=excited, inactive=inactive,
                         trimer=trimer, active=active, donor=gtp, released=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (pulse,)
# Compare matched unit opsin and transducin cohorts while varying delivered retinal.
start: dict[Stock, Quantity] = {
    retinal: 0 * U, dark: 0 * U, excited: 0 * U, inactive: 0 * U, trimer: 1 * U, active: 0 * U,
}

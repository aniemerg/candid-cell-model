"""Compare entry after equal sensory-channel pulses starting available
or refractory. PMCA and Na/K ATPase see the same finite internal ions.
All three states retain intact channels during the short comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PiezoAdaptation(Component):
    source = (
        "Q9H5I5 RHEA:29671. PMC3607045 wild-type human PIEZO2 whole-cell "
        "currents at -80 mV, inactivation tau 6.2 ms and recovery tau "
        "1.08 s. Borrow only their ratio (0.0062/1.08). Choose 4/T "
        "inactivation and 1/T drive as an illustrative train of contacts. "
        "Assume rapid relaxation between contacts, fixed inward gradients "
        "and independent entry with TRPV1-scale 1/T per open unit. No "
        "inference of ionic selectivity or membrane potential."
    )
    available: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    drive = parameter(1 / T, nonnegative=True)
    inactivation = parameter(4 / T, nonnegative=True)
    recovery = parameter((4 * 0.0062 / 1.08) / T, nonnegative=True)
    sodium_rate = parameter(1 / (U * T), nonnegative=True)
    calcium_rate = parameter(1 / (U * T), nonnegative=True)
    activate = flow(source=available, target=opened, rate=drive * available)
    adapt = flow(source=opened, target=refractory, rate=inactivation * opened)
    restore = flow(source=refractory, target=available, rate=recovery * refractory)
    sodium = flow(source=na_out, target=na_in, rate=sodium_rate * opened * na_out, publish_total=True)
    calcium = flow(source=ca_out, target=ca_in, rate=calcium_rate * opened * ca_out, publish_total=True)


available, opened, refractory = (
    cell.stock(cytosol, "piezo2_" + name, U) for name in ("available", "opened", "refractory")
)
parts: tuple[Component, ...] = (
    PiezoAdaptation(available=available, opened=opened, refractory=refractory,
                    na_out=sodium_out, na_in=sodium_in, ca_out=bath, ca_in=calcium),
)
start: dict[Stock, Quantity] = {available: 0 * U, opened: 0 * U, refractory: 0 * U}

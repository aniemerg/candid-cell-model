"""Optional single cardiac excitation using the existing calcium stores.

R03 CPX-8864 Description, inferred variant (ECO:0005610). Borrow local
calcium triggering and store dependence from the ventricular dyad model
PMC3123916. Use the shared cardiac SERCA2a pump for recovery. Count intact
preassembled channels during one opening episode. Ignore protein renewal,
membrane voltage dynamics, background leak and action potential recurrence.
The external aliquot, SR store, free cytosolic calcium, TnC binding and
mitochondrial uptake all belong in the calcium balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_serca import stored
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DyadPulse(Component):
    source = (
        "Assume an initial depolarization has already opened the supplied "
        "Cav1.2 cohort. Treat shared calcium as a proxy for local exposure "
        "during this window. Opening RyR2 requires calcium and an apposed "
        "conducting cohort. A refractory state ends release. Assume unit "
        "entry and closure rates at unit pools as for the PKD aliquot. "
        "Choose twofold faster discharge than inactivation so SR depletion "
        "can matter within one T. No calibration to current or concentration."
    )
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    reservoir: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    open_ryr: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    coupling = parameter(2 / (U * U * T), nonnegative=True)
    discharge = parameter(2 / (U * T), nonnegative=True)
    inactivation = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside,
                 rate=permeability * conducting * outside, publish_total=True)
    close = flow(source=conducting, target=inactive, rate=closure * conducting)
    trigger = flow(source=ready, target=open_ryr, rate=coupling * conducting * inside * ready)
    release = flow(source=reservoir, target=inside,
                   rate=discharge * open_ryr * reservoir, publish_total=True)
    terminate = flow(source=open_ryr, target=refractory, rate=inactivation * open_ryr)


conducting = cell.stock(cytosol, "cav12_open", U)
inactive = cell.stock(cytosol, "cav12_inactive", U)
ready = cell.stock(cytosol, "sr_ryr2_ready", U)
open_ryr = cell.stock(cytosol, "sr_ryr2_open", U)
refractory = cell.stock(cytosol, "sr_ryr2_refractory", U)
pulse = DyadPulse(
    conducting=conducting, inactive=inactive, outside=bath, inside=calcium,
    reservoir=stored, ready=ready, open_ryr=open_ryr, refractory=refractory,
)
# Closure here and STAC2 capture in l08_stac2 both draw on conducting channels.
parts: tuple[Component, ...] = (pulse, Access(pool=conducting).named("cav12_open_access"))
# Supply conducting and preload the existing stored pool for the cardiac
# scenario. The generic cell has no applied depolarization.
start: dict[Stock, Quantity] = {
    conducting: 0 * U, inactive: 0 * U, ready: 1 * U, open_ryr: 0 * U, refractory: 0 * U,
}

"""Optional Rab4A-GTP pulse in an insulin-responsive cell.

Compare central endosome outward travel and surface glucose entry with
Rab4A capture off. Both engaged and loaded hold one Rab and one KIF3
unit. Only loaded also holds retained GLUT4. Unloading feeds the existing
mobile pool and recycles preloaded Rab over a short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_insr import active, retained
from runs.contributions.l08_kif3 import motor
from runs.contributions.l08_trarg1 import mobile
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kif3Release(Component):
    source = (
        "R-HSA-2316347. PMID 12832475 insulin-dependent Rab4-KIF3 "
        "coupling in mouse 3T3-L1 adipocytes. Borrow ordering for human "
        "Rab4A. Assume one active Rab per KIF3 and insulin-dependent "
        "engagement via implicit PKC. Keep the prior release route for "
        "other motors. Assume 1 T unit capture and release, two unit "
        "demands allowed and one ATP budget per 1 T KIF3 trip. IFT "
        "already allocates KIF3. Assume protection during engagement."
    )
    signal: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(retained, capacity=limit * retained, grant=proportional)
    choice = share(engaged, capacity=limit * engaged, grant=proportional)
    engage = cycle(rate=binding * signal * rab * motor,
                   per_cycle=[move(1, rab, engaged), spend(1, motor)])
    detach = cycle(rate=release * engaged,
                   per_cycle=[move(1, engaged, rab), form(1, motor)])
    load = cycle(rate=capture * retained * engaged,
                 per_cycle=[move(1, retained, loaded), spend(1, engaged)])
    deliver = cycle(rate=transit * loaded * atp,
                    per_cycle=[move(1, loaded, mobile), form(1, rab), form(1, motor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


rab = cell.stock(cytosol, "available_rab4a_gtp", U)
engaged = cell.stock(cytosol, "rab4a_kif3", U)
loaded = cell.stock(cytosol, "rab4a_kif3_glut4", U)
route = Kif3Release(signal=active, rab=rab, motor=motor, engaged=engaged, retained=retained,
                    loaded=loaded, mobile=mobile, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {rab: 0 * U, engaged: 0 * U, loaded: 0 * U}

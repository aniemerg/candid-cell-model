"""O60282 RHEA:13065, conditional neuronal KIF5C context.

Setou et al., Nature 417 (2002), 83-87, link GRIP1 and GluR2 cargo
to dendritic kinesin heavy chain transport. Assume the mobile kinesin-1
pool represents competent KIF5C-containing motors in this scenario.
Do not add a second motor supply or infer obligatory isoform choice.
Compare MAP7D2 recruitment and local versus bulk surface delivery
during equal RAB39B-dependent receptor synthesis pulses.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import SurfaceDelivery
from runs.contributions.l12_rab39b import golgi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorTransport(Component):
    source = (
        "Assume Golgi exit selects one GluA2-containing carrier per "
        "GRIP1 and motor equivalent with capture matching bulk dispatch "
        "at unit inputs. Use rapid track occupancy with half-scale 1 U "
        "and one lumped ATP hydrolysis per completed trip, borrowing "
        "l08_apba1. Return both partners at arrival before local fusion."
    )
    cargo: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(cargo, capacity=ceiling * cargo, grant=proportional)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    select = cycle(rate=capture * motor * adaptor * cargo,
                   per_cycle=[move(1, cargo, loaded), spend(1, motor), spend(1, adaptor)])
    deliver = cycle(rate=travel * loaded * atp * track / (track + 1 * U),
                    per_cycle=[move(1, loaded, arrived), move(1, atp, adp),
                               form(1, pi), form(1, motor), form(1, adaptor)], publish_extent=True)


grip1, loaded, arrived, local = (
    cell.stock(cytosol, name, U) for name in (
        "available_grip1", "kif5c_grip1_glua2", "dendritic_glua2_carrier", "dendritic_surface_glua2",
    )
)
transport = ReceptorTransport(cargo=golgi, motor=mobile, adaptor=grip1, track=polymer, loaded=loaded,
                              arrived=arrived, atp=atp_c, adp=adp_c, pi=phosphate_c)
fusion = SurfaceDelivery(arrived=arrived, exposed=local).named("dendritic_glua2_fusion")
parts: tuple[Component, ...] = (transport, fusion)
# Loaded holds one motor and adaptor. Add loaded, arrived and local to
# the GluA2 balance. The local surface cohort excludes bulk deliveries.
start: dict[Stock, Quantity] = {s: 0 * U for s in (grip1, loaded, arrived, local)}

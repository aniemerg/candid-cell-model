"""Q96DA2. Neuronal ER-to-Golgi traffic of GluA2-containing receptors.

PMC4383008 supports GTP-bound RAB39B:PICK1 regulation of GluA2
delivery. PMID 24006491 supports MYO5A interaction. Model competing
occupancy as a hypothesis, without assigning the motor to GluA2
transport. One cargo equivalent denotes an assembled receptor with
at least one accessible GluA2 tail, separate from GluA4 homomers.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l11_copii as coat, l11_rab11b as motor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabChoice(Component):
    source = (
        "Preloaded pulse with one effector site per active Rab. Use "
        "RAB11B-MYO5A encounter scales for both partners. Assume only "
        "free Rab hydrolyses GTP at the 0.25/T l08_bloc3 reset scale. "
        "Rapid PICK1 handoff licenses export at 1/T per occupied U. "
        "No direct PICK1-SEC24 interaction is assumed."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    sorting: Stock = reads_amount(U)
    myosin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    selection = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * active * adaptor,
                 per_cycle=[move(1, active, sorting), spend(1, adaptor)])
    detach = cycle(rate=release * sorting, per_cycle=[move(1, sorting, active), form(1, adaptor)])
    recruit = cycle(rate=capture * active * myosin,
                    per_cycle=[move(1, active, held), spend(1, myosin)])
    return_motor = cycle(rate=release * held, per_cycle=[move(1, held, active), form(1, myosin)])
    hydrolyze = cycle(rate=reset * active, per_cycle=[move(1, active, inactive), form(1, pi)])
    select = cycle(rate=selection * sorting * er, per_cycle=[move(1, er, ready)], publish_extent=True)


active, inactive, adaptor, sorting, held = (
    cell.stock(cytosol, name, U) for name in (
        "rab39b_gtp", "rab39b_gdp", "available_pick1", "rab39b_pick1", "rab39b_myo5a",
    )
)
er, ready, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, stage + "_glua2_receptor", U)
    for stage in ("er", "export_ready", "copii", "outbound", "golgi", "surface")
)
route = RabChoice(active=active, inactive=inactive, pi=phosphate_c, adaptor=adaptor, sorting=sorting,
                  myosin=motor.free, held=held, er=er, ready=ready)
export = coat.Budding(cargo=ready, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("glua2_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("glua2_delivery")
# The assembled ER receptor pool is now drawn both by the selection here
# and by the FRRS1L inner-core licensing of l12b_frrs1l_glua, so its
# policy is added here with its declaration.
parts: tuple[Component, ...] = (
    route, export, delivery,
    Access(pool=er).named("er_glua2_receptor_access"),
)
# Compare RAB11B recycling and surface deliveries as PICK1 varies.
# Count held in both motor and Rab totals and sorting in PICK1 and Rab.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (active, inactive, adaptor, sorting, held, er, ready, loaded, outbound, golgi, surface)
}

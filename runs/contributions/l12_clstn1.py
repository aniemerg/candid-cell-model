"""O94985, PMID 16760430. Direct KLC1 binding and transport of
calsyntenin-positive neuronal organelles support an axonal cohort.
Q07866, PMID 9624122. Resolve a mobile heavy dimer and two KLC1
chains as for the KLC2 motor in l12_klc2_skip. Vary available KLC1
at fixed motor supply. Count free chains plus twice moving.
At fixed GluA2 and track supply compare dendritic receptor arrival
as CLSTN1 carriers capture motors. Count every stage toward CLSTN1,
coat occupancy only in loaded and motor occupancy only in moving.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxonalDocking(Component):
    source = (
        "Assume standard COPII export followed by one effective "
        "motor per Golgi-derived CLSTN1 carrier. Lump assembly at "
        "unit light-chain inputs, releasing both chains on any exit. Borrow 1 T unit "
        "association and 2 T residence from SYNE4, 1 U track scale "
        "and one effective ATP per trip from KIF5C. Stop at unloading."
    )
    motor: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(moving, capacity=limit * moving, grant=proportional)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * motor * cargo * light * light,
                 per_cycle=[move(1, cargo, moving), spend(1, motor), spend(2, light)])
    abort = cycle(rate=release * moving,
                  per_cycle=[move(1, moving, cargo), form(1, motor), form(2, light)])
    deliver = cycle(rate=travel * moving * atp * track / (track + 1 * U),
                    per_cycle=[move(1, moving, distal), form(1, motor), form(2, light),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


er, loaded, transit, golgi, moving, distal = states = tuple(
    cell.stock(cytosol, "clstn1_" + name, U) for name in
    ("er", "copii", "outbound", "golgi", "klc1_carrier", "distal_axon")
)
klc1 = cell.stock(cytosol, "free_klc1", U)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("clstn1_export"),
    AxonalDocking(motor=mobile, light=klc1, cargo=golgi, moving=moving, distal=distal, track=polymer,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start[klc1] = 1 * U  # Illustrative finite pulse preserving initial unit loading hazard.

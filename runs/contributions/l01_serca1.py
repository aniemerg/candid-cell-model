"""Early fast skeletal SR uptake competes with MYLK2 for calcium.

Compare calcium-calmodulin loading and SR storage at equal free calcium
and different active SERCA1 supplies. Count two ions on each loaded
pump before transfer. Total supplied pump is free plus loaded, adjusted
for free turnover. Treat existing cardiac cohorts as separate inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_serca import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FastRecovery(Component):
    source = (
        "O14983 RHEA:18105 for direction. PMC3972395 supports two calcium "
        "ions per ATP early at low luminal free calcium. Assume tight "
        "coupling without sarcolipin, buffered protons, rapid E2 reset. "
        "Borrow 0.5 U half-occupancy before turnover and 0.4/T transfer "
        "at unit ATP from the uninhibited l10_serca scale. Assume one "
        "binding event per T at unit calcium and 2/T state access."
    )
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    pumps = share(free, capacity=ceiling * free, grant=proportional)
    occupied = share(loaded, capacity=ceiling * loaded, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(0.4 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * free * ca * ca, per_cycle=[move(1, free, loaded), spend(2, ca)])
    release = cycle(rate=escape * loaded, per_cycle=[move(1, loaded, free), form(2, ca)])
    uptake = cycle(rate=turnover * loaded * atp,
                   per_cycle=[move(1, loaded, free), move(1, atp, adp), form(1, pi), form(2, lumen)],
                   publish_extent=True)


free = cell.stock(cytosol, "sr_available_serca1", U)
loaded = cell.stock(cytosol, "sr_serca1_two_calcium", U)
route = FastRecovery(free=free, loaded=loaded, ca=calcium, lumen=stored, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(free, 0 * U / T, source="Optional skeletal pump pulse."),
    degradation(free, 0.05 / T, source="Assume empty pumps persist for 20 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, loaded: 0 * U}

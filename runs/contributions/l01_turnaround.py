"""Optional pulse of inhibited dynein-2 arriving at the ciliary tip.

R03 Q8NCM8 551319-22 (TAS, tip), 551299-300 (NAS, retrograde IFT).
Each U represents the same assembled variant-7 complexes as l08_dynein2,
including both DYNC2H1 chains. To start before activation, seed arriving
instead of motor, together with distal IFT-A. No extra motor synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_dynein2 import cilium, motor
from runs.nuclear_inventory import cell


class TipTurnaround(Component):
    source = (
        "DOI 10.1038/nsmb.3391 motivates an inactive passenger state. "
        "DOI 10.7554/eLife.28606 Fig 2b, Chlamydomonas IFT27-GFP: first "
        "retrograde train waiting times fit gamma shape 3, rate ~1/s. "
        "Borrow the shape as three serial exponential stages for motor "
        "availability. Intermediate stages represent elapsed processing, "
        "without assigning specific chemical states. Assume a mean of "
        "1 T comparable to l08_dynein2's unit-input return trip. No "
        "conversion between experimental seconds and human model T."
    )
    arriving: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    progress = parameter(3 / T, nonnegative=True)
    enter = flow(source=arriving, target=early, rate=progress * arriving)
    remodel = flow(source=early, target=late, rate=progress * early)
    activate = flow(source=late, target=ready, rate=progress * late, publish_total=True)


arriving = cell.stock(cilium, "dynein2v7_arriving", U)
early = cell.stock(cilium, "dynein2v7_early_turnaround", U)
late = cell.stock(cilium, "dynein2v7_late_turnaround", U)
delay = TipTurnaround(arriving=arriving, early=early, late=late, ready=motor)
# Assume negligible retirement during turnaround. Only the existing motor
# supply and loss change the combined amount across all four states.
parts: tuple[Component, ...] = (delay,)
start: dict[Stock, Quantity] = {arriving: 0 * U, early: 0 * U, late: 0 * U}

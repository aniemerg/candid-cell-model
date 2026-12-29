"""Q9BXT2. PMID 21127204 Fig 3 found no significant change in
activation midpoint for gamma6 with alpha2delta1 in the beta1b
comparison. Assume a single auxiliary position per channel across
gamma4 and gamma6. Set equal opening hazards for unoccupied and
gamma6-bound channels in a matched pulse. No direct charge transfer
by gamma6 and no separate inactivation calibration.

Compare gamma4 capture, inward Ca movement and SERCA demand
with the illustrative l03_cacng4 slower gamma4 window. Track
one gamma6 in free and bound states and one per cumulative
opening, since all conducting pores enter the shared channel pool.
No recycling during this depolarization.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_cacng4 import surface, conducting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaSix(Component):
    source = (
        "Borrow gamma4 1 T capture at unit partner with association "
        "maintained through opening. Use zero opening between pulses "
        "and illustrative 1/T during matched activation."
    )
    free: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    opening = parameter(0 / T, nonnegative=True)
    dock = cycle(rate=capture * free * closed,
                 per_cycle=[move(1, closed, held), spend(1, free)], publish_extent=True)
    activate = cycle(rate=opening * held, per_cycle=[move(1, held, opened)], publish_extent=True)


free = cell.stock(cytosol, "available_cacng6", U)
held = cell.stock(cytosol, "closed_cav12_beta1b_d1_gamma6", U)
parts: tuple[Component, ...] = (
    GammaSix(free=free, closed=surface, held=held, opened=conducting),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

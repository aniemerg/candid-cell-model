"""Q8N336, PMC4036250 recombinant ELMOD substrate panel and
PMC5783965 mouse vestibular hair cells. Transfer ARF6 GAP direction
to a conditional human apical cohort. Count only free membrane ARF6
from l02_arap2, excluding EPI64-shielded molecules. Compare EPI64
occupancy and mobile ARF6 at equal PIP3 with and without ELMOD1.
The intermediate holds one GAP and one GTP-bound ARF6. Release the
enzyme unchanged, with GDP retained and one phosphate released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalReset(Component):
    source = (
        "Assume capture and hydrolysis each take 0.5 T at unit "
        "inputs, together matching ARAP2. Allow unproductive escape "
        "at the EPI64 0.5/T scale. Buffer water and magnesium."
    )
    gap: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(gap, capacity=limit * gap, grant=proportional)
    exits = share(held, capacity=limit * held, grant=proportional)
    bind = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    capture = cycle(rate=bind * gap * active,
                    per_cycle=[move(1, active, held), spend(1, gap)])
    escape = cycle(rate=off * held, per_cycle=[move(1, held, active), form(1, gap)])
    reset = cycle(rate=turnover * held, publish_extent=True,
                  per_cycle=[move(1, held, mobile), form(1, gap), form(1, pi)])


gap = cell.stock(cytosol, "apical_elmod1", U)
held = cell.stock(cytosol, "elmod1_arf6_gtp", U)
parts: tuple[Component, ...] = (
    ApicalReset(gap=gap, active=active, held=held, mobile=mobile, pi=phosphate_c),
    synthesis(gap, 0 * U / T, source="Optional apical GAP pulse."),
    degradation(gap, 0.1 / T, source="Borrow 10 T free ARAP2 lifetime."),
)
start: dict[Stock, Quantity] = {gap: 0 * U, held: 0 * U}

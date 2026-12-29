"""Optional ciliated pulse. Seed tip and active motor together, e.g. 1 U each.

R03 CPX-26365 Description and GO:0035721, GO:0016887 (ECO:0005547).
Count intact variant-7 complexes including both Q8NCM8 heavy chains. Human
dynein-2 reconstitution (doi:10.1038/nsmb.3391 Fig 6) supports suppressing
motility until retrograde activation. Start after turnaround with competent
motors. Do not transfer engineered train speeds or infer light-chain effects.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_cplane import available
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetrogradeIFT(Component):
    source = (
        "CPX-26365. Return the peripheral IFT-A content of a distal train cohort "
        "to the existing available pool after immediate unloading. Treat ciliary "
        "ATP as equilibrated with cytosol and assume rapid motor reuse. Borrow "
        "l08_kif3's pooled 1 ATP budget U per cargo U and 1 T trip at unit "
        "motor and ATP. This absorbs track length and repeated steps. Water "
        "and phosphate implicit."
    )
    active: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    unload = cycle(
        rate=activity * active * distal * atp,
        per_cycle=[move(1, distal, returned), move(1, atp, adp)],
        publish_extent=True,
    )


cilium = cell.subject("cilium", "compartment")
tip = cell.stock(cilium, "distal_peripheral_ift_a", U)
motor = cell.stock(cilium, "active_dynein2_variant7", U)
retrograde = RetrogradeIFT(active=motor, distal=tip, returned=available, atp=atp_c, adp=adp_c)
supply = synthesis(motor, 0 * U / T, source="No replenishment in the pulse. Override for ongoing delivery.")
loss = degradation(motor, 0.02 / T, source="Assume 50 T mean lifetime as in l08_kif3.")
parts: tuple[Component, ...] = (retrograde, supply, loss)
# No added ciliary cohort by default, consistent with l12_cplane.
start: dict[Stock, Quantity] = {tip: 0 * U, motor: 0 * U}

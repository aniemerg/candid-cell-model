"""O15247. Cytosolic CLIC2 regulates skeletal SR calcium release.

PMID 19356589, skeletal SR vesicles and purified RyR1. Longer closed
times and lower open probability motivate a reversible delay before
Cav1.1-triggered opening. PMID 17945253 does not identify a native
chloride gradient for a membrane-inserted cohort here. Use soluble
CLIC2 only. One effective inhibitory contact per ready tetramer.
Held counts one CLIC2 and four RyR1 subunits. No calcium is bound
or lost during this interaction.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l03_cav11 import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Clic2Retention(Component):
    source = (
        "Assume 1 T mean closed dwell and equal capture at 1 U free "
        "CLIC2. Resolve inhibition by a completely unavailable fraction "
        "rather than assigning a measured microscopic gating constant. "
        "Share two free pools per T across competing demands."
    )
    channel: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    channels = share(channel, capacity=limit * channel, grant=proportional)
    partners = share(inhibitor, capacity=limit * inhibitor, grant=proportional)
    bind = cycle(rate=capture * channel * inhibitor,
                 per_cycle=[move(1, channel, held), spend(1, inhibitor)],
                 publish_extent=True)
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, channel), form(1, inhibitor)],
                   publish_extent=True)


free = cell.stock(cytosol, "soluble_clic2", U)
held = cell.stock(cytosol, "sr_ryr1_clic2_closed", U)
parts: tuple[Component, ...] = (
    Clic2Retention(channel=ready, inhibitor=free, held=held),
    synthesis(free, 0 * U / T, source="Optional muscle cohort without replenishment."),
    degradation(free, 0.05 / T, source="Assume free lifetime 20 T beyond gating pulse."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

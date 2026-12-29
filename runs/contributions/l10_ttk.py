"""TTK completes the BUB1 docking site for MAD1.

PMC8391104, human BUB1-MAD1 recognition. Use Thr461, the MPS1
target after CDK1 priming of Ser459, instead of attributing the
priming serine to TTK. Restrict input to a pulse of primed BUB1:BUB3
at accessible kinetochore sites. Assume prior MELT phosphorylation.
Keep BUB1 in the primed, recruitment-ready or template pool until
template loss. No stable TTK occupancy or recycling of phosphate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l08_knl_mad import bub
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CheckpointPhosphorylation(Component):
    source = (
        "Assume active kinetochore MPS1 converts primed sites at "
        "1/T at unit kinase and ATP, matching MAD1 recruitment. "
        "One additional phosphate per BUB1, proton buffered."
    )
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=activity * kinase * primed * atp,
        per_cycle=[move(1, primed, ready), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_kinetochore_ttk", U)
primed = cell.stock(cytosol, "bub1_ps459_bub3", U)
reaction = CheckpointPhosphorylation(kinase=active, primed=primed, ready=bub, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, primed: 0 * U}

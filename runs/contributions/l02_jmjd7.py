"""A cytosolic DRG1 cohort competes with eRF1 for oxygen and 2-oxoglutarate.

R03 P0C870 GO:0106155, GO:0005829. Mass spectrometry in
doi:10.1038/s41589-018-0071-y identifies DRG1 and DRG2 as substrates.
Follow DRG1 alone without assigning any effect on GTPase activity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DrgHydroxylation(Component):
    source = (
        "Assume one accessible lysine and productive coupling. Borrow JMJD4 "
        "0.5/T fractional rate at unit stocks and its shared oxygen limit."
    )
    active: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    hydroxylate = cycle(
        rate=activity * active * client * donor * oxygen,
        per_cycle=[move(1, client, modified), spend(1, donor), spend(1, oxygen),
                   form(1, acid), form(1, gas)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_jmjd7", U)
client = cell.stock(cytosol, "unmodified_drg1", U)
modified = cell.stock(cytosol, "hydroxylated_drg1", U)
reaction = DrgHydroxylation(active=active, client=client, modified=modified, donor=keto,
                            oxygen=oxygen, acid=succinate, gas=gas)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Constant supply of iron-loaded catalyst at steady 1 U."),
    degradation(active, 0.05 / T, source="Assume the same 20 T mean lifetime as JMJD4."),
)
# Compare eRF1 modification against zero DRG1 input. Match the eRF1 pulse.
# Total DRG1 stays fixed and each modified unit transfers five carbons to 4+1.
start: dict[Stock, Quantity] = {active: 1 * U, client: 0.25 * U, modified: 0 * U}

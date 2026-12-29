"""One retinol pulse partitions between RBP1/LRAT and droplet oxidation.

Q7Z5P4 rows 509998–510000 (RHEA:21284, EXP) and 510129 (IDA).
doi:10.1002/hep.30350 supports retinol oxidation by droplet-associated
human HSD17B13 in cell assays. Use competent full-length protein on the
cytosolic face. Assume freely exchanging retinol at the interface and
no direct transfer from RBP1. Cytosolic NAD+ supplies the redox pair.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinolOxidation(Component):
    source = (
        "RHEA:21284 forward pulse, buffered H+. Assume low load and "
        "negligible product inhibition. Match the direct LRAT hazard "
        "of 0.25/T at 1 U enzyme and 1 U cosubstrate. Stop at retinal "
        "without inferring subsequent acid production."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * alcohol * oxidized,
        per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "droplet_active_hsd17b13", U)
retinal = cell.stock(cytosol, "all_trans_retinal", U)
oxidation = RetinolOxidation(enzyme=active, alcohol=retinol, aldehyde=retinal,
                             oxidized=nad, reduced=nadh)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced insertion at unit active amount.")
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime, longer than the retinol pulse.")
parts: tuple[Component, ...] = (oxidation, supply, loss)
# Add retinal to the free + bound + ester balance for the l11_rbp1 pulse.
start: dict[Stock, Quantity] = {active: 1 * U, retinal: 0 * U}

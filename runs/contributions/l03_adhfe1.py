"""Q8IWW8, PMID 16435184. Human liver extract assayed with
gamma-hydroxybutyrate and 2-ketoglutarate. Apply apparent Km values
0.17 and 1.2 mM respectively to this reaction only. The distinct
(S)-3-hydroxybutyrate reaction in RHEA:23048 makes acetoacetate.
Keep D-2HG separate from the L-2HG dehydrogenase substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_abat import ssa
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxyacidTransfer(Component):
    source = (
        "Use an illustrative fixed-volume scale of 1 mM per U of each "
        "free substrate. Assume separable saturation and active site "
        "turnover of 1/T for 0.25 U/T at both half points and 1 U "
        "enzyme. Extract-specific activity cannot set absolute enzyme "
        "turnover here. Restrict to initial forward flux with low products."
    )
    enzyme: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    kg = parameter(1.2 * U, nonnegative=True)
    kh = parameter(0.17 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * hydroxy / (kh + hydroxy) * keto / (kg + keto),
        per_cycle=[spend(1, hydroxy), spend(1, keto), form(1, aldehyde), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_adhfe1", U)
hydroxy = cell.stock(matrix, "4_hydroxybutyrate", U)
reduced = cell.stock(matrix, "d_2_hydroxyglutarate", U)
route = HydroxyacidTransfer(enzyme=active, hydroxy=hydroxy, keto=alpha_ketoglutarate,
                            aldehyde=ssa, reduced=reduced)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced unit matrix supply."),
    degradation(active, 0.05 / T, source="Borrow ALDH5A1 lifetime of 20 T."),
)
# At equal GABA input vary the 4-carbon pulse. ABAT loses access
# to 2-KG while ALDH5A1 gains SSA. Each D-2HG formed accounts for
# one SSA supplied without consuming a free pyridine nucleotide.
start: dict[Stock, Quantity] = {active: 1 * U, hydroxy: 0 * U, reduced: 0 * U}

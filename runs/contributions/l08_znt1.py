"""MAR06370 Q9Y6M5. Human ZnT1 structural evidence for proton
dependence (PMIDs 39422023 and 39111308). Select a zinc-loaded
cytosolic pulse and inward proton drive. Borrow two H+ per Zn
from the family approximation in l08_zinc (ZnT2 model Fig 4,
doi:10.1371/journal.pcbi.1006882). Coupling in these pools is
assumed. Omit calcium exchange and channel trafficking.

At fixed total exchangeable zinc vary active surface dimers and
compare ZIP4 retrieval and lysosomal loading. Count exported zinc
in the same external pool as ZIP4. Transfer two proton equivalents
from the surface bath per export, distinct from lysosomal acid.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_zip4 import outside, mobile
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceZincExport(Component):
    source = (
        "Two independent sites per dimer. Borrow ZIP4 0.25 U zinc "
        "midpoint and 0.5/T turnover per site. Assume two independent "
        "1 U proton binding steps. Ignore reverse transport initially."
    )
    dimer: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    zinc_half = parameter(0.25 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    _occupied = donor / (1 * U + donor)
    export = cycle(
        rate=2 * turnover * dimer * free / (zinc_half + free) * _occupied * _occupied,
        per_cycle=[move(1, free, bath), move(2, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_slc30a1_dimer", U)
parts: tuple[Component, ...] = (
    SurfaceZincExport(dimer=active, free=mobile, bath=outside, donor=h_out, spent=h_in),
    synthesis(active, 0 * U / T, source="Optional assembled plasma membrane pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T surface residence, slow relative to uptake."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

parts = (*parts, *shared_draws(active))

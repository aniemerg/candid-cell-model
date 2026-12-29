"""P56750 PMID 22402829, proximal nephron localization and renal
epithelial junction measurements. Resolve paracellular chloride
alone. Model a separate proximal lumen. In this renal context use
the common surface chloride bath as interstitium for KCC4.

Contrast a luminal chloride excess at fixed permissive KCC4.
Paracellular absorption increases the external chloride available
for KCl return. Count chloride across proximal lumen, interstitium
and cell. No direct transfer from junction to cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_tjp1 import docked, linked
from runs.contributions.l06_slc6a14 import chloride_out
from runs.contributions.l08_cldn15 import ParacellularReturn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProximalChloride(ParacellularReturn):
    source = (
        "Assume mature opposing strands. Reuse CLDN15 geometry, "
        "0.5 U TJP1 support midpoint and 0.05/(U T) permeability "
        "as uncalibrated scales. Here reverse is chloride absorption "
        "and recycle is backflux. Assume no voltage or water coupling."
    )


channels = cell.stock(cytosol, "proximal_cldn17_pores", U)
lumen = cell.stock(cytosol, "proximal_luminal_chloride", U)
route = ProximalChloride(channels=channels, docked=docked, linked=linked,
                         lumen=lumen, serosa=chloride_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(channels, 0 * U / T, source="Optional proximal tubule pulse."),
    degradation(channels, 0.1 / T, source="Borrow CLDN15 10 T residence."),
)
start: dict[Stock, Quantity] = {channels: 0 * U, lumen: 3 * U}

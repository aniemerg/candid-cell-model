"""MAR08529, RHEA:59421. Compare uptake from the same bath with or
without surface AOC3. Track carbon in extracellular aldehyde or the
remaining methylamine pools, nitrogen in those amines or ammonium.
Buffer proton exchange and water. No cytosolic formaldehyde credit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_aoc1 import ExternalDiamineOxidation, oxygen, ammonium, px
from runs.contributions.l08_rhag import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SurfaceMonoamineOxidation(ExternalDiamineOxidation):
    source = (
        "Q16853 human AOC3, PMID 9653080 endothelial surface localization "
        "and primary amine oxidation. Use the extracellular substrate "
        "available to transport. Count mature copper and TPQ-loaded sites "
        "and borrow AOC1 dilute 0.25/(U² T) for comparison only."
    )


active = cell.stock(cytosol, "surface_active_aoc3", U)
aldehyde = cell.stock(cytosol, "formaldehyde_outside", U)
route = SurfaceMonoamineOxidation(active=active, aldehyde=aldehyde, outside=bath,
                                   oxygen=oxygen, ammonium=ammonium, peroxide=px.peroxide)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional endothelial delivery only."),
    degradation(active, 0.05 / T, source="Assume 20 T mean residence at surface."),
)
start: dict[Stock, Quantity] = {active: 0 * U, aldehyde: 0 * U}

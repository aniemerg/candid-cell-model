"""Human-GEM 2.2.0 MAR20073 (CC BY 4.0), Q9NUN7.
Supply a resolved ER 20:4 dihydroceramide pulse. At equal
KDSR input compare SPHK1 ATP demand and arachidonate returning
to ACSL4 across active ACER3. Preserve the C18 saturated base
and free one C20:4 chain per hydrolysis. Keep the C16 and C24
dihydroceramide cohorts separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_kdsr import base
from runs.contributions.l11_alox12 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UnsaturatedCeramidase(Component):
    source = (
        "PMC2832947 human ACER3 specificity for unsaturated long "
        "N-acyl chains. Use MAR20073 for this exact cohort. Assume "
        "hydrolysis at 1/T at unit active enzyme in the dilute regime, "
        "rapid leaflet exchange to KDSR and free fatty acid pools. "
        "Water, metal occupancy and permissive pH buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sphingoid: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * substrate,
                      per_cycle=[move(1, substrate, sphingoid), form(1, acyl)], publish_extent=True)


active = cell.stock(cytosol, "er_active_acer3", U)
lipid = cell.stock(cytosol, "er_dihydroceramide_c20_4", U)
parts: tuple[Component, ...] = (
    UnsaturatedCeramidase(enzyme=active, substrate=lipid, sphingoid=base, acyl=acid),
    synthesis(active, 0.05 * U / T, source="Assume unit ER cohort at balance."),
    degradation(active, 0.05 / T, source="Borrow KDSR 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, lipid: 0 * U}

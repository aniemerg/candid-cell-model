"""P08574 RHEA:11484 belongs to assembled complex III. PMC4200240
describes animal HCCS recognition of both c-type cytochromes. Here
choose membrane-anchored CYC1 facing the intermembrane space.
Use the matrix index for IMS-facing proteins as in l10_respiration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytochromeC1Maturation(Component):
    source = (
        "Assume one reduced heme per accessible CYC1 chain, ready "
        "thiols and fast folding. One holo CYC1 per complex III "
        "protomer complement. Borrow UQCC6 unit capture rate and "
        "two T assembly time at unit partners."
    )
    synthase: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    joining = parameter(0.5 / (U * T), nonnegative=True)
    mature = cycle(
        rate=activity * synthase * apo * heme,
        per_cycle=[spend(1, apo), spend(1, heme), form(1, holo)], publish_extent=True,
    )
    allocate = cycle(
        rate=joining * holo * rest,
        per_cycle=[spend(1, holo), spend(1, rest), form(1, complete)], publish_extent=True,
    )


active, apo, heme, holo, rest = (
    cell.stock(matrix, name, U) for name in (
        "ims_active_hccs", "ims_apo_cyc1", "ims_available_ferrous_heme",
        "ims_holo_cyc1", "ciii_sets_without_cyc1",
    )
)
before_ten = cell.stock(matrix, "ciii_holo_cyc1_before_uqcr10_rieske", U)
route = CytochromeC1Maturation(synthase=active, apo=apo, heme=heme, holo=holo,
                               rest=rest, complete=before_ten)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced mature HCCS supply."),
    degradation(active, 0.05 / T, source="Illustrative 20 T lifetime exceeds assembly."),
)
# Replace initial completion sets with rest and apo. Compare a unit
# heme pulse vs absence at equal quinol. Only mature III reduces two
# mobile cytochromes c per quinol here. Bound c1 remains in III.
start: dict[Stock, Quantity] = {
    before_ten: 0 * U, active: 1 * U, apo: 0 * U, heme: 0 * U, holo: 0 * U, rest: 0 * U,
}

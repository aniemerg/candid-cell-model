"""One secreted GGH cohort, Q92820 row 588188 and RHEA:56784.

Restrict the extracellular substrate to (6S)-THF-Glu2. One cleavage
leaves THF monoglutamate outside and releases a glutamate available
for EAAT2 entry. Keep the cytosolic FPGS diglutamate distinct. Assume
permissive extracellular acidity during the pulse without inferring
activity in all baths or a specific tissue. Buffer water.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_eaat2 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailHydrolysis(Component):
    source = (
        "PMID 11005824, annotated apparent Km 29.45 µM for THF-Glu2. "
        "Assume 100 µM/U accessible substrate in the bath for this term. "
        "Assume maximum cleavage of one substrate per site per T to "
        "compare with the EAAT2 transport pulse. No fitted secretion rate."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    half = parameter(0.2945 * U)
    activity = parameter(1 / T, nonnegative=True)
    remove = cycle(rate=activity * enzyme * substrate / (half + substrate),
                   per_cycle=[move(1, substrate, core), form(1, glutamate)],
                   publish_extent=True)


# External stocks use the same boundary convention as glutamate.
active = cell.stock(cytosol, "secreted_ggh_sites", U)
substrate = cell.stock(cytosol, "external_thf_diglutamate", U)
core = cell.stock(cytosol, "external_thf_monoglutamate", U)
route = TailHydrolysis(enzyme=active, substrate=substrate, core=core, glutamate=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional presecreted cohort only."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime in the external phase."),
)
# Compare EAAT2 with fixed bath input and variable GGH. The THF core
# balance is closed and monoglutamate formation counts glutamate release.
start: dict[Stock, Quantity] = {active: 0 * U, substrate: 0 * U, core: 0 * U}

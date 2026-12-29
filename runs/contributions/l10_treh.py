"""MAR01812 stoichiometry at the exposed epithelial surface.
PMID 9427547 supports GPI anchoring and intestinal expression of
O43280. Supply a luminal pulse as in l10_si. Compare SGLT1 uptake
with matched sodium and trehalose. Count two glucose equivalents
per residual disaccharide and buffer water.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l08_trarg1 import outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Trehalase(Component):
    source = (
        "E-JABS 6 p19 ref 7 reports human kidney trehalase Km 3 mM "
        "and pH optimum 5.7. Transfer Km to the intestinal cohort "
        "provisionally, assuming 1 mM/U and SI-like 1/T turnover. "
        "Ignore product inhibition during initial uptake."
    )
    surface: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    km = parameter(3 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    split = cycle(rate=turnover * surface * sugar / (km + sugar),
                  per_cycle=[spend(1, sugar), form(2, glucose)], publish_extent=True)


active = cell.stock(cytosol, "brush_border_active_treh", U)
trehalose = cell.stock(cytosol, "trehalose_outside", U)
reaction = Trehalase(surface=active, sugar=trehalose, glucose=outside)
parts: tuple[Component, ...] = (
    reaction,
    # Hydrolysis here and GLUT8 uptake in l09_glut8_trehalose both spend this pulse.
    Access(pool=trehalose).named("trehalose_outside_access"),
    synthesis(active, 0 * U / T, source="Optional active pulse without replenishment."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, trehalose: 0 * U}

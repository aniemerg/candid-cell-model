"""O95571 RHEA:12981. PMID 23144459, human iron-containing
persulfide dioxygenase. Apparent GSSH Km 0.34 mM, specific Vmax
113 micromol/min/mg at 22 C with equimolar GSSH and GSH. Do not
scale specific activity by an uncalibrated protein amount. Keep
matrix sulfite separate from the intermembrane SUOX compartment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_sqor import gssh
from runs.contributions.l02_glrx2 import reduced
from runs.contributions.l03_tmlhe import oxygen
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PersulfideOxygenation(Component):
    source = (
        "Use 1 mM/U GSSH locally, giving 0.34 U. Assume constant "
        "iron occupancy and no explicit GSH stimulation. Choose unit "
        "oxygen half response and turnover 1/T, matching the unit-input "
        "SQOR scale at saturation. Water and protons buffered."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    sulfite: Stock = reads_amount(U)
    half = parameter(0.34 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * active * substrate / (half + substrate) * oxygen / (1 * U + oxygen),
        per_cycle=[spend(1, substrate), spend(1, oxygen), form(1, gsh), form(1, sulfite)],
        publish_extent=True,
    )


active = cell.stock(matrix, "iron_loaded_ethe1", U)
sulfite = cell.stock(matrix, "sulfite", U)
route = PersulfideOxygenation(active=active, substrate=gssh, oxygen=oxygen,
                               gsh=reduced, sulfite=sulfite)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balance import and metal loading at unit enzyme."),
    degradation(active, 0.05 / T, source="Borrow SQOR mean residence of 20 T."),
)
# At fixed SQOR input vary available oxygen. Each sulfite produced
# returns one GSH for GLRX2 or SQOR. Sulfide + GSSH + sulfite tracks
# sulfur through this branch independently of glutathione backbone.
start: dict[Stock, Quantity] = {active: 1 * U, sulfite: 0 * U}

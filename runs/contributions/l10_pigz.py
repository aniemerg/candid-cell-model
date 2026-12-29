"""R-HSA-162797. A PIGZ-positive ER cohort extends the PIGB product.

Taron et al. 2004, cited by Reactome, support human four-mannose GPI
production. Dol-P-Man donor assignment is comparative inference. Return
one Dol-P after glycosyl transfer. The additional demand competes with
PIGV, PIGB, ALG9 and POMT. Keep the product distinct from Man3 without
assuming a different protein anchoring efficiency or native abundance.
Count four mannoses per extended lipid in the GPI balance.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l12_pigb import MannoseTransfer, donor, man3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


pigz = cell.stock(cytosol, "er_active_pigz", U)
man4 = cell.stock(cytosol, "er_gpi_man4", U)
# Borrow PIGB's 1/(U² T) low-load scale and carrier recycling.
extension = MannoseTransfer(
    active=pigz, donor=donor, carrier=dol_p, target_site=man3, product=man4,
).named("pigz_man4")
parts: tuple[Component, ...] = (
    extension,
    synthesis(pigz, 0 * U / T, source="Optional PIGZ pulse without additional delivery."),
    degradation(pigz, 0.1 / T, source="Borrow PIGB active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {pigz: 0 * U, man4: 0 * U}

"""O43272 RHEA:23784 PMID 15662599. Matrix-facing PRODH retains
FAD and transfers two electrons to one ubiquinone per L-proline.
Buffer released proton. P5C joins the equilibrated GSA pool shared
with ALDH4A1, OAT and PYCR2. PRODH2 uses a distinct hydroxylated pair.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_prodh2 import HydroxyprolineOxidation
from runs.contributions.l03_pycr2 import proline, p5c
from runs.contributions.l10_respiration import ubiquinone, ubiquinol
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProlineOxidation(HydroxyprolineOxidation):
    source = (
        "O43272. Borrow the PRODH2 dilute two-substrate law and "
        "1/(U² T) effective coefficient at unit Q for comparison. "
        "No assumption of shared active sites."
    )


active = cell.stock(matrix, "inner_membrane_holo_prodh", U)
route = ProlineOxidation(enzyme=active, substrate=proline, product=p5c,
                         q=ubiquinone, qh2=ubiquinol)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balance unit FAD-loaded delivery."),
    degradation(active, 0.05 / T, source="Borrow PYCR2 model lifetime of 20 T."),
)
# At fixed PYCR2 compare complex III input and ALDH4A1 access.
# One full PYCR2-PRODH turn preserves proline plus P5C, consumes
# one NAD(P)H and reduces one Q. Include other P5C routes separately.
start: dict[Stock, Quantity] = {active: 1 * U}

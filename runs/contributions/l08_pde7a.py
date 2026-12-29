"""Q13946 RHEA:25277. Restrict this cohort to cytosolic PDE7A1.
PMID 8389765 characterized human HCP1 in yeast. Borrow its 0.2 µM
cAMP Km as a proxy for PDE7A1 (0.2 U using the PDE4C bulk scale).
Do not infer abundance, membrane activity or binding to PKA.

Compare the cAMP pulse available to PKA at equal PDE7A1 versus PDE7B
active amounts. For dilute substrate the assumed equal saturated
turnover gives a 0.13/0.2 demand ratio before shared allocation.
Each successful cycle adds one AMP and removes one cAMP.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_pde4a import hydrolysis_type, amp, camp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BulkPde7a1(hydrolysis_type(0.2 * U)):
    source = (
        "Assume uniform cytosolic access and 1/T maximum per active "
        "site as for PDE7B. Buffer metals, water and product protons."
    )


active = cell.stock(cytosol, "active_pde7a1_sites", U)
route = BulkPde7a1(enzyme=active, substrate=camp, product=amp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional active cytosolic cohort."),
    degradation(active, 0.05 / T, source="Borrow PDE7B lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

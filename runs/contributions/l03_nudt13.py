"""Q86X67 RHEA:48868, R-HSA-6810472. Resolve only reduced NADH
in the matrix. PMC5626787 reports mouse Nudt13 NADH Km 0.34 mM,
kcat 7/s in vitro. Borrow midpoint at illustrative local 1 mM/U,
without transferring absolute turnover to human mitochondrial T.
Buffer permissive divalent metal, water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_nudt6 import nmnh
from runs.contributions.l03_oxidation import nadh
from runs.contributions.l03_rars2 import amp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReducedDinucleotideLoss(Component):
    source = "Set low NADH slope to NUDT6 0.05/(U T). Vmax per site = slope times midpoint."
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    adenylate: Stock = reads_amount(U)
    km = parameter(0.34 * U, within=(0.001, 1000))
    k = parameter(0.017 / T, nonnegative=True)
    cleave = cycle(rate=k * active * donor / (km + donor),
                   per_cycle=[move(1, donor, reduced), form(1, adenylate)],
                   publish_extent=True)


active = cell.stock(matrix, "active_nudt13", U)
# Newly supplied NUDT13 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_nudt13
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as nudt13_location
from runs.nuclear_inventory import cell as nudt13_inventory
from runs.contributions.l09_turnover import Access as nudt13_access
nudt13_unloaded = nudt13_inventory.stock(nudt13_location, "nudt13_unloaded", U)
nudt13_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    ReducedDinucleotideLoss(active=active, donor=nadh, reduced=nmnh, adenylate=amp),
    synthesis(nudt13_unloaded, 0.05 * U / T, source="Balance illustrative matrix cohort."),
    degradation(nudt13_unloaded, nudt13_retirement, source="Borrow NUDT6 lifetime of 20 T."),
)
# Vary NUDT13 at matched NADH and Q. Each NADH diverted from
# complex I retains the reducing equivalent in NMNH and releases AMP.
start: dict[Stock, Quantity] = {active: 1 * U}
start[nudt13_unloaded] = 0 * U
parts = (*parts,
    nudt13_access(pool=nudt13_unloaded).named("bl_nudt13_unloaded_access"),
    nudt13_access(pool=active).named("bl_nudt13_competent_access"),
)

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
parts: tuple[Component, ...] = (
    ReducedDinucleotideLoss(active=active, donor=nadh, reduced=nmnh, adenylate=amp),
    synthesis(active, 0.05 * U / T, source="Balance illustrative matrix cohort."),
    degradation(active, 0.05 / T, source="Borrow NUDT6 lifetime of 20 T."),
)
# Vary NUDT13 at matched NADH and Q. Each NADH diverted from
# complex I retains the reducing equivalent in NMNH and releases AMP.
start: dict[Stock, Quantity] = {active: 1 * U}

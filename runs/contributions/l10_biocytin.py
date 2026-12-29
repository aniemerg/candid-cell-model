"""Human-GEM MAR07661, P43251. Separate the intracellular pool
from the apical l03_btd reaction. A finite biocytin pulse represents
completed proteolysis of biotinylated sites before the run. Count
one vitamin and one lysine per site. Compare HLCS loading of apo-ACC2
and lysine available for mitochondrial exchange at equal external input.
Retiring carboxylases still leave the modeled system.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l06_hlcs_acc2 import biotin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InternalSalvage(Component):
    source = (
        "RHEA:77172. Human-GEM assigns cytosolic access. Intracellular "
        "availability uncertain, so require a distinct optional BTD pulse. "
        "Borrow l03_btd dilute cleavage 1/(U T) with water buffered."
    )
    enzyme: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=k * enzyme * conjugate,
                  per_cycle=[spend(1, conjugate), form(1, vitamin), form(1, amino)],
                  publish_extent=True)


active = cell.stock(cytosol, "intracellular_active_btd", U)
biocytin = cell.stock(cytosol, "biocytin", U)
reaction = InternalSalvage(enzyme=active, conjugate=biocytin, vitamin=biotin, amino=lys_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional active pulse without replenishment."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, biocytin: 0 * U}

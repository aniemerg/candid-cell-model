"""P48163 RHEA:18253. ME1 competes with citrate export for malate
returned by cytosolic MDH1. Each C4 consumed gives C3 pyruvate
available to LDH or mitochondrial entry, one CO2 and one NADPH.

UniProt apparent Km values come from separate human enzyme studies:
271 µM malate (PMID 8187880, cytosolic preparations) and 1.39 µM
NADP+ (PMID 7757881, brain preparations). Combine provisionally under
l10_acly's local 100 µM/U assumption. Keep the direction oxidative
during this pulse with permissive Mg and limited product buildup.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l03_slc25a1 import malate_c
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MalicDecarboxylation(Component):
    source = (
        "Approximate independent saturation at 2.71 and 0.0139 U. "
        "Borrow ACLY synthetic 1/T maximum per active unit."
    )
    enzyme: Stock = reads_amount(U)
    malate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(
        rate=turnover * enzyme * malate / (2.71 * U + malate)
        * oxidized / (0.0139 * U + oxidized),
        per_cycle=[spend(1, malate), spend(1, oxidized), form(1, keto),
                   form(1, carbon), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_me1", U)
reaction = MalicDecarboxylation(
    enzyme=active, malate=malate_c, oxidized=nadp, keto=pyruvate, carbon=gas, reduced=nadph,
)
# Newly supplied ME1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_me1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as me1_location
from runs.nuclear_inventory import cell as me1_inventory
from runs.contributions.l09_turnover import Access as me1_access
me1_unloaded = me1_inventory.stock(me1_location, "me1_unloaded", U)
me1_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    reaction, Access(pool=malate_c).named("cytosolic_malate_access"),
    synthesis(me1_unloaded, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(me1_unloaded, me1_retirement, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
start[me1_unloaded] = 0 * U
parts = (*parts,
    me1_access(pool=me1_unloaded).named("bl_me1_unloaded_access"),
    me1_access(pool=active).named("bl_me1_competent_access"),
)

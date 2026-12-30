"""NAD-dependent free L-fucose oxidation, separate from GDP-fucose.

Q9BPX1 GO:0047834 IDA 645447 and GO:0005829 IDA 645451. PMCID
PMC11293516, recombinant human and rabbit enzyme with product analysis
by MS and NMR, identifies L-fucose and L-fucono-1,5-lactone. Stop at
initial lactone before rearrangement or hydrolysis. Buffer protons.
Follow competition with GAPDH for NAD+ and LDH4 use of generated NADH.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_fuca1 import cyt as fucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FucoseOxidation(Component):
    source = (
        "Forward pulse with finite free sugar. Assume low NAD+ dependence "
        "and half saturation at half the pulse, giving 0.5 U/T at unit sugar "
        "at unit enzyme and NAD+. No absolute assay rates transferred."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    lactone: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    half = parameter(0.172 * U, within=(0.001, 1000))
    activity = parameter(0.75 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # HSD17B14 Q9BPX1, human apparent Km 172 uM for L-fucose, PMID 38944119.
    # Assume 1000 micromolar per U for l_fucose. Replace the assumed midpoint and retain the limiting rate.
    # HSD17B14 Q9BPX1, human apparent Km 149 uM for NAD(+), PMID 38944119.
    # Assume 1000 micromolar per U for nad_plus. Retain the original low-substrate slope.
    apparent_hsd17b14_oxidized = parameter(0.149 * U, within=(1e-8, 100000))
    oxidize = cycle(
        rate=(activity * enzyme * oxidized * sugar / (half + sugar))
                 * apparent_hsd17b14_oxidized / (apparent_hsd17b14_oxidized + oxidized),
        per_cycle=[spend(1, sugar), spend(1, oxidized), form(1, lactone), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_hsd17b14", U)
lactone = cell.stock(cytosol, "l_fucono_1_5_lactone", U)
reaction = FucoseOxidation(enzyme=active, sugar=fucose, lactone=lactone, oxidized=nad, reduced=nadh)
# HSD17B14 forms a 4-chain enzyme. Mature HSD17B14 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
hsd17b14_assembly = homomer(
    "HSD17B14", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q9BPX1 (HSD17B14), RHEA:81515. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# FUOM carries the synthetic free sugar pulse. FUCA1 owns the shared beta substrate.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(hsd17b14_assembly.chain, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, lactone: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l10_hsd17b14_active_access"),
)
parts = (*parts, *hsd17b14_assembly.parts)
start.update(hsd17b14_assembly.start)

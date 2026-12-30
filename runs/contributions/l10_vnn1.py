"""O95497 RHEA:13445, PMID 11491533 and PMID 25478849. Use mature
GPI-anchored VNN1 with active site exposed to the same extracellular
bath as SMVT. Offer R-pantetheine, distinct from pantethine. The
released vitamin competes with lipoate for sodium-dependent entry
before PANK consumption. Retain cysteamine outside, without inferring
access to cytosolic ADO. Each cleavage adds one unit to each branch.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l08_smvt import vitamin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfacePantetheinase(Component):
    source = (
        "Assume 1 U half response to natural pantetheine and maximum "
        "1/T per active site on the surface transport timescale. "
        "Water implicit. No transfer of synthetic reporter kinetics."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(
        rate=turnover * enzyme * substrate / (1 * U + substrate),
        per_cycle=[spend(1, substrate), form(1, vitamin), form(1, thiol)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_gpi_vnn1", U)
substrate = cell.stock(cytosol, "outside_r_pantetheine", U)
thiol = cell.stock(cytosol, "outside_cysteamine", U)
reaction = SurfacePantetheinase(enzyme=active, substrate=substrate, vitamin=vitamin, thiol=thiol)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, thiol: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=substrate).named("bl_l10_vnn1_substrate_access"),
)

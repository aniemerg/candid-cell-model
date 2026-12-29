"""Limited MDM2 cleavage under an optional active CASP2 pulse.

R03 P42575 GO:0004197. Human cell experiments PMC3160283 identify
an N-terminal product retaining p53 binding but lacking the C-terminal
RING. Stop at fragment inventories. No p53 outcome or death program
inferred. The existing ARF-dependent SUMO route targets the N-terminal
region, so carry an attached tag with the N fragment if present.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_arf import mdm, modified
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Separation(Component):
    source = (
        "PMC3160283. Count active protease equivalents in the nuclear "
        "cohort and assume equal accessibility of both MDM2 forms. "
        "An illustrative 1 T lifetime at 1 U enzyme matches the scale "
        "of SUMO transfer. Keep each fragment stable during the pulse."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    carboxyl: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * enzyme * intact,
                per_cycle=[spend(1, intact), form(1, amino), form(1, carboxyl)],
                publish_extent=True)


enzyme = cell.stock(nucleus, "active_casp2", U)
amino = cell.stock(nucleus, "mdm2_n_fragment", U)
tagged = cell.stock(nucleus, "sumo_mdm2_n_fragment", U)
carboxyl = cell.stock(nucleus, "mdm2_c_fragment", U)
parts: tuple[Component, ...] = (
    Separation(enzyme=enzyme, intact=mdm, amino=amino, carboxyl=carboxyl).named("cut_mdm2"),
    Separation(enzyme=enzyme, intact=modified, amino=tagged, carboxyl=carboxyl).named("cut_sumo_mdm2"),
    Access(pool=mdm).named("mdm2_access"), Access(pool=modified).named("sumo_mdm2_access"),
    synthesis(enzyme, 0 * U / T, source="Only preactivated enzyme in this pulse."),
    degradation(enzyme, 0.5 / T, source="Assume 2 T active lifetime to limit exposure within 4 T."),
)
# Free + modified + C fragment counts parent equivalents. Both N states
# together equal C, and tagged N retains a unit in the SUMO balance.
start: dict[Stock, Quantity] = {
    enzyme: 0 * U, amino: 0 * U, tagged: 0 * U, carboxyl: 0 * U,
}

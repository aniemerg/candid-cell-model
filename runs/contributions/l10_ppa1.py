"""At fixed aminoacylation output, increasing active PPA1 accelerates
phosphate return to GAPDH and MTAP. Hydrolysis alone preserves
2 PPi + Pi in phosphorus equivalents. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyrophosphateHydrolysis(Component):
    source = (
        "Q15181 RHEA:24576 PMID 33036755. Borrow Mg.PPi Km 140 micromolar "
        "from purified human erythrocyte activity (PMID 656444), without "
        "assuming isoform identification. Approximate PPi as Mg-complexed "
        "at fixed free Mg, local 100 micromolar/U as in l10_mvk. Assume "
        "a limiting 1/T per active site on the aminoacylation timescale."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    maximal = parameter(1 / T, nonnegative=True)
    km = parameter(1.4 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=maximal * sites * substrate / (km + substrate),
        per_cycle=[spend(1, substrate), form(2, product)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_ppa1_sites", U)
reaction = PyrophosphateHydrolysis(sites=active, substrate=ppi, product=phosphate_c)
# Newly supplied PPA1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ppa1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ppa1_location
from runs.nuclear_inventory import cell as ppa1_inventory
from runs.contributions.l09_turnover import Access as ppa1_access
ppa1_unloaded = ppa1_inventory.stock(ppa1_location, "ppa1_unloaded", U)
ppa1_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    reaction,
    synthesis(ppa1_unloaded, 0.1 * U / T, source="Assume balanced site replacement at 1 U."),
    degradation(ppa1_unloaded, ppa1_retirement, source="Assume 10 T lifetime, slower than PPi processing."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start[ppa1_unloaded] = 0 * U
parts = (*parts,
    ppa1_access(pool=ppa1_unloaded).named("bl_ppa1_unloaded_access"),
    ppa1_access(pool=active).named("bl_ppa1_competent_access"),
)

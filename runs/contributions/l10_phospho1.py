"""Release head groups for CHKB while competing with CDP-ethanolamine synthesis.

Q8TCT1 GO:0052732, GO:0052731 and GO:0005829. Recombinant human PHOSPHO1
(PMID 15175005) showed apparent Km 3.0 microM phosphoethanolamine and
11.4 microM phosphocholine, Mg dependence and pH optimum near 6.7.
Use a synthetic fixed-volume scale of 10 microM/U for these two substrates.
Assume permissive Mg, buffered water and one competitive active site.
This cytosolic scenario excludes extracellular mineral deposition.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import proportional, share
from runs.contributions.l06_chkb import choline, ethanolamine, phosphocholine, phosphoethanolamine
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeadGroupRelease(Component):
    source = (
        "Assume equal maximal turnover 1/T for both donors, and up to "
        "2 pools/T phosphoethanolamine throughput shared with l12_sgpl1. "
        "Follow CDP-ethanolamine and ATP spent on repeated phosphorylation."
    )
    enzyme: Stock = reads_amount(U)
    pea: Stock = reads_amount(U)
    pcho: Stock = reads_amount(U)
    etn: Stock = reads_amount(U)
    cho: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k_e = parameter(0.3 * U, within=(0.001, 1000))
    k_c = parameter(1.14 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pea, capacity=ceiling * pea, grant=proportional)
    release_etn = cycle(
        rate=turnover * enzyme * pea / (pea + k_e * (1 + pcho / k_c)),
        per_cycle=[spend(1, pea), form(1, etn), form(1, pi)],
        publish_extent=True,
    )
    release_cho = cycle(
        rate=turnover * enzyme * pcho / (pcho + k_c * (1 + pea / k_e)),
        per_cycle=[spend(1, pcho), form(1, cho), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_phospho1", U)
reaction = HeadGroupRelease(enzyme=active, pea=phosphoethanolamine, pcho=phosphocholine,
                            etn=ethanolamine, cho=choline, pi=phosphate_c)
# Newly supplied PHOSPHO1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_phospho1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as phospho1_location
from runs.nuclear_inventory import cell as phospho1_inventory
from runs.contributions.l09_turnover import Access as phospho1_access
phospho1_unloaded = phospho1_inventory.stock(phospho1_location, "phospho1_unloaded", U)
phospho1_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    reaction,
    synthesis(phospho1_unloaded, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(phospho1_unloaded, phospho1_retirement, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
start[phospho1_unloaded] = 0 * U
parts = (*parts,
    phospho1_access(pool=phospho1_unloaded).named("bl_phospho1_unloaded_access"),
    phospho1_access(pool=active).named("bl_phospho1_competent_access"),
)

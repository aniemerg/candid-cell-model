"""Track cytosolic reducing power left after a biliverdin IX-alpha pulse.

Compare shared NADPH and TXNRD1 reduction at fixed initial NADPH with and
without biliverdin. NADPH plus NADP is conserved by this step. Residual
reducing power is available to other pathways, including lipid synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BiliverdinReduction(Component):
    source = (
        "R03 P53004 303202 (IDA, cytosol), RHEA:15793 in reverse. "
        "PMID 7929092, human liver cytosolic fractions: use the IX-alpha "
        "activity and favored physiological donor NADPH. Omit alternative "
        "NADH use and buffer protons. Assume dilute substrates, matching "
        "TXNRD1's illustrative 1/T turnover at unit substrate and donor."
    )
    enzyme: Stock = reads_amount(U)
    biliverdin: Stock = reads_amount(U)
    bilirubin: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # BLVRA P53004, human apparent Km 3.2 uM for NADPH, PMID 8631357.
    # Assume 100 micromolar per U for nadph. Retain the original low-substrate slope.
    apparent_blvra_reduced = parameter(0.032 * U, within=(1e-8, 100000))
    reduce = cycle(
        rate=(activity * enzyme * biliverdin * reduced)
                 * apparent_blvra_reduced / (apparent_blvra_reduced + reduced),
        per_cycle=[spend(1, biliverdin), spend(1, reduced), form(1, bilirubin), form(1, oxidized)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_blvra", U)
biliverdin = cell.stock(cytosol, "biliverdin_ix_alpha", U)
bilirubin = cell.stock(cytosol, "bilirubin_ix_alpha", U)
reaction = BiliverdinReduction(
    enzyme=active, biliverdin=biliverdin, bilirubin=bilirubin, reduced=nadph, oxidized=nadp,
)
# Newly supplied BLVRA must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_blvra
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as blvra_location
from runs.nuclear_inventory import cell as blvra_inventory
from runs.contributions.l09_turnover import Access as blvra_access
blvra_unloaded = blvra_inventory.stock(blvra_location, "blvra_unloaded", U)
blvra_retirement = 0.05 / T

supply = synthesis(blvra_unloaded, 0.05 * U / T, source="Assume steady replacement of one unit BLVRA.")
loss = degradation(blvra_unloaded, blvra_retirement, source="Assume a 20 T lifetime as for FTCD.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# No substrate pulse by default. The shared NADPH supply is independent.
start: dict[Stock, Quantity] = {active: 1 * U, biliverdin: 0 * U, bilirubin: 0 * U}


# BLVRA (UniProt P53004, RHEA:15797) supplies the cytosol pool read by BiliverdinReduction.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "BLVRA", blvra_unloaded, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[blvra_unloaded] = 0 * U
parts = (*parts,
    blvra_access(pool=blvra_unloaded).named("bl_blvra_unloaded_access"),
    blvra_access(pool=active).named("bl_blvra_competent_access"),
)

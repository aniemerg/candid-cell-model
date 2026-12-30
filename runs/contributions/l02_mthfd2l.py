"""Oxidative NAD arm of matrix MTHFD2L during a methylene-THF pulse.

Q9H903 GO:0004487 and GO:0004477 (IEA). Mammalian enzyme work,
PMID 24733394, demonstrates dual cofactor use. Resolve only NAD-linked
throughput here with permissive Mg and phosphate. NADP activity remains
unquantified. Both steps retain the same enzyme. Ignore reverse flux,
water and proton balance during a short forward pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_oxidation import nad, nadh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FolateOxidation(Component):
    source = (
        "Assume low occupation and matched 1/T fractional rates at 1 U "
        "enzyme and NAD. Intermediate accumulation distinguishes the two "
        "activities. Count one NADH per oxidized one-carbon unit."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=oxidation * active * substrate * oxidized,
                    per_cycle=[spend(1, substrate), spend(1, oxidized),
                               form(1, intermediate), form(1, reduced)], publish_extent=True)
    open_ring = flow(source=intermediate, target=product, rate=hydrolysis * active * intermediate)


active = cell.stock(matrix, "active_mthfd2l", U)
methylene = cell.stock(matrix, "methylene_thf", U)
methenyl = cell.stock(matrix, "methenyl_thf", U)
formyl = cell.stock(matrix, "formyl_thf", U)
route = FolateOxidation(active=active, substrate=methylene, intermediate=methenyl,
                        product=formyl, oxidized=nad, reduced=nadh)
# Newly supplied MTHFD2L must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_mthfd2l
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as mthfd2l_location
from runs.nuclear_inventory import cell as mthfd2l_inventory
from runs.contributions.l09_turnover import Access as mthfd2l_access
mthfd2l_unloaded = mthfd2l_inventory.stock(mthfd2l_location, "mthfd2l_unloaded", U)
mthfd2l_retirement = 0.1 / T

supply = synthesis(mthfd2l_unloaded, 0.1 * U / T, source="Balanced effective import at 1 U.")
loss = degradation(mthfd2l_unloaded, mthfd2l_retirement, source="Assume lifetime 10 T as in l06_mterf4.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, methylene: 0 * U, methenyl: 0 * U, formyl: 0 * U}


# MTHFD2L (UniProt Q9H903, RHEA:22892) supplies the matrix pool read by FolateOxidation.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MTHFD2L", mthfd2l_unloaded, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[mthfd2l_unloaded] = 0 * U
parts = (*parts,
    mthfd2l_access(pool=mthfd2l_unloaded).named("bl_mthfd2l_unloaded_access"),
    mthfd2l_access(pool=active).named("bl_mthfd2l_competent_access"),
)

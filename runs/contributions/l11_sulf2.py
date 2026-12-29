"""Compare surface heparan retention of VEGFA165 and VEGFR2 activation.

Add bound to ligand, original site and 6-O-sulfate totals. Edited chains
enter existing SGSH processing and sulfate feeds SLC13A1. Keep the
fibronectin-bound cohort distinct. Vary mature extracellular SULF2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_sulf1 import original, edited, sulfate
from runs.contributions.l10_esm1 import vegf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GrowthFactorRelease(Component):
    source = (
        "Q8IWU5 PMID 16417632 HSulf-2 mobilization of VEGF on heparin. "
        "Extrapolate to one compatible internal GlcNS6S per surface "
        "chain, intact N sulfate. Assume ligand occupancy shields against "
        "uptake, HPSE and SULF1 until dissociation or SULF2 editing. "
        "Match ESM1 unit-input capture and SULF1 processing scale, "
        "2 T spontaneous residence and two pools/T access. Assume "
        "dilute sites, negligible binding after editing, buffered water."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    ligand_access = share(ligand, capacity=limit * ligand, grant=proportional)
    bound_access = share(bound, capacity=limit * bound, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * ligand * free,
                 per_cycle=[move(1, free, bound), spend(1, ligand)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, free), form(1, ligand)])
    edit = cycle(rate=activity * enzyme * free,
                 per_cycle=[move(1, free, product), form(1, sulfate)], publish_extent=True)
    mobilize = cycle(rate=activity * enzyme * bound,
                     per_cycle=[move(1, bound, product), form(1, sulfate), form(1, ligand)],
                     publish_extent=True)


active = cell.stock(cytosol, "external_active_sulf2", U)
bound = cell.stock(cytosol, "surface_hs_glcns6s_vegfa165", U)
route = GrowthFactorRelease(enzyme=active, free=original, bound=bound, ligand=vegf,
                            product=edited, sulfate=sulfate)
supply = synthesis(active, 0 * U / T, source="Optional secreted enzyme pulse.")
loss = degradation(active, 0.1 / T, source="Borrow SULF1 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}

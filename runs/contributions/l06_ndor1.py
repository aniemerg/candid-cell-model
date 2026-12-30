"""Compare a soluble heme acceptor pulse with newly matured CIAPIN1.

Supply l12_bola2.message, cytosolic NADPH and optional soluble oxidized
cytochrome b5. Compare NDOR1 turnover on and off. Each NADPH conversion
on these routes gives two one-electron reductions. Count reduced CIAPIN1
alongside l12_bola2.holo when balancing the two-cluster recipient cohort.
Only the first reduction pulse is tracked. Downstream oxidation is open.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l12_bola2 import holo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NDOR1Reduction(Component):
    source = (
        "Q9UHB4 rows 741912 and 741970 (IDA). PMID 23596212 human "
        "NDOR1-anamorsin interaction supports one redox center per "
        "loaded CIAPIN1 here. PMID 12871938 in vitro soluble cytochrome "
        "b5-dependent activity motivates a separate optional heme route. "
        "Keep the assay acceptor distinct from ER b5. Assume FAD and FMN "
        "loaded, rapid consecutive transfers to two acceptors, and equal "
        "binding weights. At unit NADPH and enzyme and 1 U combined "
        "acceptor, 1 U/T total reduction by assumption."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ciapin: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    b5: Stock = reads_amount(U)
    b5_reduced: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cluster = cycle(
        rate=activity * enzyme * donor * ciapin / (ciapin + b5 + 1 * U),
        per_cycle=[move(1, donor, spent), move(2, ciapin, reduced)],
        publish_extent=True,
    )
    heme = cycle(
        rate=activity * enzyme * donor * b5 / (ciapin + b5 + 1 * U),
        per_cycle=[move(1, donor, spent), move(2, b5, b5_reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ndor1", U)
reduced = cell.stock(cytosol, "reduced_ciapin1", U)
b5 = cell.stock(cytosol, "soluble_b5_oxidized", U)
b5_reduced = cell.stock(cytosol, "soluble_b5_reduced", U)
transfer = NDOR1Reduction(
    enzyme=active, donor=nadph, spent=nadp, ciapin=holo, reduced=reduced,
    b5=b5, b5_reduced=b5_reduced,
)
# Newly supplied NDOR1 must acquire FAD before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ndor1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ndor1_location
from runs.nuclear_inventory import cell as ndor1_inventory
from runs.contributions.l09_turnover import Access as ndor1_access
ndor1_unloaded = ndor1_inventory.stock(ndor1_location, "ndor1_unloaded", U)
ndor1_retirement = 0.05 / T

supply = synthesis(ndor1_unloaded, 0.05 * U / T, source="Assume balanced expression at 1 U active NDOR1.")
loss = degradation(ndor1_unloaded, ndor1_retirement, source="Borrow synthetic FDXR turnover.")
parts: tuple[Component, ...] = (transfer, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, reduced: 0 * U, b5: 0 * U, b5_reduced: 0 * U}


# NDOR1 (UniProt Q9UHB4, RHEA:67716) supplies the cytosol pool read by NDOR1Reduction.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NDOR1", ndor1_unloaded, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[ndor1_unloaded] = 0 * U
parts = (*parts,
    ndor1_access(pool=ndor1_unloaded).named("bl_ndor1_unloaded_access"),
    ndor1_access(pool=active).named("bl_ndor1_competent_access"),
)

parts = (*parts, *shared_draws(reduced))

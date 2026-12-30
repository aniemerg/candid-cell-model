"""Q9Y3D2 RHEA:24164 in the repair direction. PMID 18424444
supports mammalian MSRB2 recycling by thioredoxin. Assume matrix
TXN2 can reduce its sulfenic intermediate. PMC3190932 supports
the NADPH/TXNRD2/TXN2 link in mammalian heart mitochondria.

With equal protein R-sulfoxide pulses, compare P5CS substrate
availability at different MSRB2 supply. Count one repaired site per
turnover. Repair extent equals TXNRD2 extent plus increases in
sulfenic enzyme and TXN2 disulfide. Keep total TXN2 fixed and buffer
water and protons. Do not infer a specific protein target.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_p5cs import nadph, nadp
from runs.contributions.l05_txnrd1 import ThioredoxinReduction
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixRepair(Component):
    source = __doc__
    ready: Stock = reads_amount(U)
    sulfenic: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    repaired: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    # Two equal half-T steps at unit substrates. Protect occupied
    # enzyme from loss and allot 3/T for free enzyme including decay.
    limit = parameter(3 / T, nonnegative=True)
    access = share(ready, capacity=limit * ready, grant=proportional)
    reduce = parameter(2 / (U * T), nonnegative=True)
    recycle = parameter(2 / (U * T), nonnegative=True)
    repair = cycle(rate=reduce * ready * damaged,
                   per_cycle=[move(1, ready, sulfenic), move(1, damaged, repaired)], publish_extent=True)
    reset = cycle(rate=recycle * donor * sulfenic,
                  per_cycle=[move(1, donor, disulfide), move(1, sulfenic, ready)], publish_extent=True)


class MatrixReduction(ThioredoxinReduction):
    source = "PMC3190932. Borrow cytosolic dimer turnover of 1/T at unit substrate and donor."


ready, sulfenic, damaged, repaired, reduced, oxidized, dimer = (
    cell.stock(matrix, name, U) for name in (
        "active_msrb2", "sulfenic_msrb2", "protein_met_r_sulfoxide", "msrb2_repaired_met",
        "txn2_dithiol", "txn2_disulfide", "active_txnrd2_dimer",
    )
)
# Newly supplied MSRB2 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_msrb2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as msrb2_location
from runs.nuclear_inventory import cell as msrb2_inventory
from runs.contributions.l09_turnover import Access as msrb2_access
msrb2_unloaded = msrb2_inventory.stock(msrb2_location, "msrb2_unloaded", U)
msrb2_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    MatrixRepair(ready=ready, sulfenic=sulfenic, damaged=damaged, repaired=repaired,
                 donor=reduced, disulfide=oxidized).named("msrb2_matrixrepair"),
    MatrixReduction(enzyme=dimer, oxidized=oxidized, reduced=reduced, nadph=nadph, nadp=nadp),
    synthesis(msrb2_unloaded, 0.1 * U / T, source="Assume unit free steady MSRB2 after import."),
    degradation(msrb2_unloaded, msrb2_retirement, source="Borrow MSRA lifetime of 10 T."),
    synthesis(dimer, 0.05 * U / T, source="Assume 0.5 U assembled TXNRD2 at steady state."),
    degradation(dimer, 0.1 / T, source="Borrow TXNRD1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    ready: 1 * U, sulfenic: 0 * U, damaged: 0 * U, repaired: 0 * U,
    reduced: 1 * U, oxidized: 0 * U, dimer: 0.5 * U,
}
start[msrb2_unloaded] = 0 * U
parts = (*parts,
    msrb2_access(pool=msrb2_unloaded).named("bl_msrb2_unloaded_access"),
)

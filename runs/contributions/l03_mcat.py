"""A malonyl donor pulse links ACP loading to the shared matrix CoA pool.

Q8IVS2 row 526784 (IDA). Purified human mitochondrial proteins in
PMID 12882974 support a mature holo carrier and narrow donor specificity.
Follow malonyl transfer only. One free unit is already phosphopantetheinylated.
Changing the donor pulse at fixed carrier tests supply for condensation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_pdk4 import coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixMalonylTransfer(Component):
    source = (
        "R03 GO:0004314, EC 2.3.1.39, Reactome R-HSA-8933547. "
        "Assume linear dependence below saturation, with a 1/T initial "
        "fractional loading rate at unit enzyme and donor. This resolves "
        "carrier limitation over 4 T without fitting a physical rate."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    malonyl: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=activity * enzyme * donor * free,
        per_cycle=[spend(1, donor), spend(1, free), form(1, malonyl), form(1, released)],
        publish_extent=True,
    )
    # Human-GEM 2.2.0 MAR01517 permits reverse transfer. Use a symmetric
    # dilute comparison (unknown equilibrium), with matched 1 U pools.
    # Raising free CoA then opposes OXSM supply while preserving both
    # free + loaded ACP and CoA + malonyl-CoA across these transfers.
    back = parameter(1 / (U * U * T), nonnegative=True)
    unload = cycle(
        rate=back * enzyme * malonyl * released,
        per_cycle=[spend(1, malonyl), spend(1, released), form(1, donor), form(1, free)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_mcat", U)
donor = cell.stock(matrix, "malonyl_coa", U)
free = cell.stock(matrix, "free_holo_acp", U)
malonyl = cell.stock(matrix, "malonyl_acp", U)
transfer = MatrixMalonylTransfer(enzyme=active, donor=donor, free=free, malonyl=malonyl, released=coa)
# PMID 29449567 Data 2 row 2582, nondividing human hepatocytes.
# Whole-protein proxy with a local illustrative 10 min/T clock.
decay = 0.693147 / (((66.609 + 72.616) / 2) * 6 * T)
supply = synthesis(active, decay * (1 * U), source="Balance processed MCAT at assumed 1 U.")
loss = degradation(active, decay, source="Use mean hepatocyte half-life for active MCAT.")
parts: tuple[Component, ...] = (
    transfer, supply, loss, Access(pool=malonyl).named("matrix_malonyl_acp_access"),
)
# Reference condition has no added malonyl-CoA. No background abundance inferred.
start: dict[Stock, Quantity] = {active: 1 * U, donor: 0 * U, free: 1 * U, malonyl: 0 * U}


# MCAT (UniProt Q8IVS2, RHEA:41792) supplies the matrix pool read by MatrixMalonylTransfer.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MCAT", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

"""A malonyl donor pulse links ACP loading to the shared matrix CoA pool.

Q8IVS2 row 526784 (IDA). Purified human mitochondrial proteins in
PMID 12882974 support a mature holo carrier and narrow donor specificity.
Follow malonyl transfer only. One free unit is already phosphopantetheinylated.
Changing the donor pulse at fixed carrier tests supply for condensation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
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


active = cell.stock(matrix, "active_mcat", U)
donor = cell.stock(matrix, "malonyl_coa", U)
free = cell.stock(matrix, "free_holo_acp", U)
malonyl = cell.stock(matrix, "malonyl_acp", U)
transfer = MatrixMalonylTransfer(enzyme=active, donor=donor, free=free, malonyl=malonyl, released=coa)
supply = synthesis(active, 0.05 * U / T, source="Assume steady processed MCAT supply at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime, slow relative to loading.")
parts: tuple[Component, ...] = (transfer, supply, loss)
# Reference condition has no added malonyl-CoA. No background abundance inferred.
start: dict[Stock, Quantity] = {active: 1 * U, donor: 0 * U, free: 1 * U, malonyl: 0 * U}

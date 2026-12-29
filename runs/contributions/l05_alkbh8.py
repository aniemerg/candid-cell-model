"""Pass ELP3 product to the existing CTU1/2 thiolation route.

Reactome R-HSA-6786500. Select cytosolic tRNA-Glu for the l04_elp3
cohort because it is shared with thiolation. Do not route tRNA-Arg
into that pool. PMID 20123966 (mammalian tRNA analysis and enzyme
assays) supports TRMT112 dependence and methylation before thiolation.
Assume rapid SAM and SAH exchange as in ELP3. Resolve only ALKBH8's
methyltransferase function.

With the initial l05_mocs3.target set to zero, supply sulfur and compare
positive versus zero methylation. Sum U34, cm5U, mcm5U and mcm5s2U.
The new SAH extent counts methyl transfers, excluding radical SAM use
by ELP3. Any independently supplied mcm5U bypasses this step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_elp3 import cm5u
from runs.contributions.l05_mocs3 import target
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WobbleMethylation(Component):
    source = (
        "One methyl per cm5U carboxylate. Match the ELP3 illustrative "
        "1/T substrate hazard at 0.25 U complex and 4 U SAM."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * substrate * donor,
                     per_cycle=[move(1, substrate, product), move(1, donor, released)], publish_extent=True)


active = cell.stock(cytosol, "active_alkbh8_trmt112", U)
reaction = WobbleMethylation(enzyme=active, substrate=cm5u, product=target, donor=sam, released=sah)
supply = synthesis(active, 0.025 * U / T, source="Assume steady cytosolic assembly at 0.25 U.")
loss = degradation(active, 0.1 / T, source="Borrow ELP3 10 T mean lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 0.25 * U}

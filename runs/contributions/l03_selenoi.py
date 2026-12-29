"""Q9C0D9 GO:0004307, PMID 17132865 (human EPT1 donor specificity),
PMC7397746 (human cell lipid labeling). Resolve only the diacyl route.
Pool Golgi and ER accessible DAG and PE on an assumed fast exchange
timescale. Treat metal occupancy as included in competent enzyme.
Borrow CEPT1 transfer at 1/(U² T) as a neutral equal-access comparison,
ignoring chain preference, ether lipids and distinct transport delays.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l05_cept_pe import EthanolamineTransfer
from runs.contributions.l12_sgpl1 import cdp_ethanolamine
from runs.contributions.l03_slc25a36 import cmp_c
from runs.contributions.l12_pigg import dag, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeadAccess(Component):
    source = "At unit DAG and unit catalysts allow the sum of both transfer hazards."
    head: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(head, capacity=ceiling * head, grant=proportional)


active = cell.stock(cytosol, "active_golgi_selenoi", U)
access = HeadAccess(head=cdp_ethanolamine)
reaction = EthanolamineTransfer(
    enzyme=active, head=cdp_ethanolamine, dag=dag, cmp=cmp_c, pe=donor,
).named("selenoi_diacyl_transfer")
supply = synthesis(active, 0.05 * U / T, source="Balance loss at assumed unit Golgi enzyme.")
loss = degradation(active, 0.05 / T, source="Illustrative 20 T residence, slow vs transfer.")
parts: tuple[Component, ...] = (access, reaction, supply, loss)
# Compare with enzyme and supply absent during SGPL1 input. CEPT1
# competes for both substrates. Each transfer gives PIGG one PE donor
# and returns one cytidyl equivalent as CMP.
start: dict[Stock, Quantity] = {active: 1 * U}

"""Q9Y619 RHEA:70787. PMID 12807890, human ORC1 in proteoliposomes,
ornithine and citrulline Km 0.22 and 2.52 mM. Treat as separate
half-response proxies at 1 mM/U on both faces, consistent with ORC2.
Select the hepatic OTC product export mode. Count one buffered proton
exported per citrulline, balancing inward ornithine charge. Assume
rapid IMS exchange and omit slippage, reverse flux and uniport.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_cps1 import citrulline as inside, ornithine as matrix_orn
from runs.contributions.l06_arg1 import ornithine
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OrnithineReturn(Component):
    source = (
        "Assume equal maximal turnover to ORC2, 1/T, and cap total "
        "ornithine access at the sum of unit encounter hazards 2/T. "
        "Only seed matrix ornithine via input or ORC2. A closed "
        "exchange cannot start without matrix citrulline."
    )
    carrier: Stock = reads_amount(U)
    supply: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    ko = parameter(0.22 * U, nonnegative=True)
    kc = parameter(2.52 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(supply, capacity=limit * supply, grant=proportional)
    swap = cycle(
        rate=turnover * carrier * supply / (ko + supply) * counter / (kc + counter),
        per_cycle=[spend(1, supply), spend(1, counter), form(1, imported), form(1, exported)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a15", U)
citrulline = cell.stock(cytosol, "citrulline", U)
route = OrnithineReturn(carrier=active, supply=ornithine, imported=matrix_orn,
                        counter=inside, exported=citrulline)
# PMID 29449567 Data 2 row 4399, nondividing human hepatocyte
# 160.381 and 139.151 h. Approximate active carrier by the gene
# mean half-life, using local 10 min/T as for citrin.
loss_rate = 0.693147 / (149.766 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss_rate * (1 * U), source="Balance unit ORC1 delivery."),
    degradation(active, loss_rate, source="Hepatocyte estimate above."),
)
# At fixed ARG1 pulse vary ORC1 to change OTC replenishment and
# ORC2 demand. Every exported citrulline accounts for one imported ornithine.
start: dict[Stock, Quantity] = {active: 1 * U, citrulline: 0 * U}

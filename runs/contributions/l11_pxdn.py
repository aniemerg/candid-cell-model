"""First NC1 sulfilimine bond on an already assembled collagen IV node.

Keep the 7S junction intact. Each marked node still counts four NC1
pairs and eight alpha345 protomers. Compare unmarked and first-marked
nodes at equal alpha5 and different extracellular peroxide supply. Do
not interpret a single bond as complete mechanical stabilization.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_collagen7s import node
from runs.contributions.l03_collagen_iv import collagen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NetworkMaturation(Component):
    source = (
        "Q92626, R-HSA-9926520, PMID 22842973 NC1 crosslink formation. "
        "PMID 29573705 peroxide origin unresolved. Assume native matrix "
        "bromide is recycled, one peroxide consumed per productive bond, "
        "water buffered. Resolve only the first accessible NC1 bond in "
        "the alpha345 node, with no assigned chain pair or order in vivo. "
        "Use an illustrative 1 U peroxide half-response since isolated "
        "peroxidase assays do not measure intact node conversion. Assume "
        "0.25/T marking at unit enzyme and peroxide, like 7S assembly."
    )
    enzyme: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    link = cycle(rate=activity * enzyme * unmarked * peroxide / (peroxide + 1 * U),
                 per_cycle=[move(1, unmarked, marked), spend(1, peroxide)], publish_extent=True)


enzyme = cell.stock(cytosol, "matrix_bound_active_pxdn", U)
peroxide = cell.stock(cytosol, "extracellular_h2o2", U)
marked = collagen("first_7s_node_345_with_nc1_crosslink")
route = NetworkMaturation(enzyme=enzyme, peroxide=peroxide, unmarked=node, marked=marked)
supply = synthesis(enzyme, 0.05 * U / T, source="Assume matrix delivery balancing loss at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Assume matrix residence of five marking intervals.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, peroxide: 0 * U, marked: 0 * U}

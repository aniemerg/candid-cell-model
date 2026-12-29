"""R-HSA-2426676. Purvis & Hohenester PMCID PMC3531742 reconstituted
ternary short-arm nodes. Apply the 111 encounter model to soluble 511
with shared beta1 and gamma1 interfaces including netrin competition.
Assume the alpha5 completion step takes the alpha1 rates (1/(U T)
and 0.1/T), permissive calcium. Soluble-only MMP14 and nidogen capture
see one fewer trimer per masked state, two per pair and three per node.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_ntn4 import LamininNode, ligand
from runs.contributions.l09_laminin511 import secreted
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


blocked, pair, node = (
    cell.stock(cytosol, "laminin511_ln_" + state, U)
    for state in ("ntn4", "pair", "node")
)
parts: tuple[Component, ...] = (
    Access(pool=ligand).named("external_ntn4_access"),
    Access(pool=pair).named("laminin511_ln_pair_access"),
    LamininNode(ligand=ligand, trimer=secreted, blocked=blocked,
                pair=pair, node=node).named("laminin511_node_assembly"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (blocked, pair, node)}

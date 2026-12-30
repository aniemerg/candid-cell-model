"""One mobile ribose 1,5-bisphosphate pool.

RHEA:70899 and RHEA:80811 give the same alpha-D-ribose product.
Assume rapid mixing within cytosol. No downstream loss is specified.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

r15bp = cell.stock(cytosol, "ribose_1_5_bisphosphate", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {r15bp: 0 * U}

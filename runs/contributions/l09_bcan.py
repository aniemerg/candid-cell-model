"""R-HSA-3788075. PMID 16133547 reports two major brevican
fragments with ADAMTS5 or ADAMTS4 in a 293T expression study.
Choose soluble secreted brevican and the existing extracellular
ADAMTS5 fraction. Transfer substrate identity only. Use a neural
matrix pulse with aggrecan to compare the amount of enzyme free
for aggrecan cleavage. No expression levels inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_adamts5 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BrevicanCleavage(AggrecanCollagenase):
    source = (
        "Use the same committed enzyme bookkeeping as MMP13. Borrow "
        "unit-input capture 1/T and residence 5 T pending kinetic data. "
        "One interdomain cut per free core gives an N-terminal and a "
        "C-terminal product. No HA or HAPLN1 on this input."
    )


bcan = cell.stock(cytosol, "matrix_soluble_brevican", U)
held = cell.stock(cytosol, "matrix_adamts5_bcan", U)
amino = cell.stock(cytosol, "matrix_adamts_bcan_n_fragment", U)
carboxyl = cell.stock(cytosol, "matrix_adamts_bcan_c_fragment", U)
parts: tuple[Component, ...] = (
    BrevicanCleavage(enzyme=active, substrate=bcan, bound=held, residual=amino, released=carboxyl),
    Access(pool=active).named("free_adamts5_access"),
)
# Count held once in enzyme and substrate balances. Retain both fragment totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in (bcan, held, amino, carboxyl)}

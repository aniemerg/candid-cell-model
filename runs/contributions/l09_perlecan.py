"""R-HSA-3814820. PMID 15591058 supports LG3 release from the
C-terminal endorepellin domain. Extrapolate to exposed domain V
of matrix perlecan. Select BMP1 from the alternatives. Assume DAG1
occupancy shields that substrate. After cleavage neither fragment
counts as intact domain V for l02_hspg2. Fragment binding unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import bmp1
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PerlecanProcessing(Component):
    source = (
        "Borrow l02_col7a1 extracellular 1/(U T) capture and 1 T "
        "per cleavage. One cut, buffered water and immediate release "
        "of active BMP1 for collagen or pro-LOX processing."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * intact,
                 per_cycle=[spend(1, enzyme), move(1, intact, held)])
    split = cycle(rate=turnover * held,
                  per_cycle=[move(1, held, remainder), form(1, domain), form(1, enzyme)],
                  publish_extent=True)


held = cell.stock(cytosol, "extracellular_bmp1_perlecan", U)
remainder = cell.stock(cytosol, "matrix_perlecan_without_lg3", U)
lg3 = cell.stock(cytosol, "extracellular_perlecan_lg3", U)
parts: tuple[Component, ...] = (
    PerlecanProcessing(enzyme=bmp1, intact=perlecan, held=held, remainder=remainder, domain=lg3),
    Access(pool=perlecan).named("intact_perlecan_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, remainder, lg3)}

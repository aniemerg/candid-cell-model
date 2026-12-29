"""Human-GEM MAR03374 P42126. Keep 5Z and 8Z during ECI1
rearrangement. The 3E,5Z,8Z triene can re-enter hydration
after reverse exchange or be used by ECH1 (NCBI Gene 1891).
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_decr1 import eci1
from runs.contributions.l03_linoleate import c14_enoyl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TrieneShift(Component):
    source = (
        "Borrow l03_decr1 trans-3 coefficient symmetrically. "
        "Assume dilute exchange with unit equilibrium ratio."
    )
    enzyme: Stock = reads_amount(U)
    direct: Stock = reads_amount(U)
    shifted: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    divert = flow(source=direct, target=shifted, rate=k * enzyme * direct, publish_total=True)
    restore = flow(source=shifted, target=direct, rate=k * enzyme * shifted, publish_total=True)


shifted = cell.stock(matrix, "trans_3_cis_5_8_c14_coa", U)
parts: tuple[Component, ...] = (
    TrieneShift(enzyme=eci1, direct=c14_enoyl, shifted=shifted),
    Access(pool=c14_enoyl).named("n6_c14_hydration_access"),
    Access(pool=shifted).named("n6_c14_shifted_access"),
)
# Net diversion withholds one C14 from HADHA without consuming NADPH.
start: dict[Stock, Quantity] = {shifted: 0 * U}

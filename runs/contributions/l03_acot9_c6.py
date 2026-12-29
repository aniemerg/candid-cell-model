"""Human-GEM MAR10374. Q9Y305 C6 branch from ACAA2 output.
PMID 23864032 reports a lower Vmax for mouse ACOT9 with hexanoyl
than butyryl thioester. Borrow only the ordering, assuming equal
affinity. Use l03_acot9 for active supply and turnover across donors.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_acot9 import active, coa, nadh
from runs.contributions.l09_echs1 import shortened
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class HexanoateRelease(Component):
    source = (
        "Assume half the illustrative C4 dilute coefficient, same "
        "CoA and NADH inhibition at 1 U each, buffered water and H+. "
        "Neglect binding competition at low joint substrate load."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    _fraction = (1 * U * U) / ((1 * U + free) * (1 * U + reduced))
    split = cycle(rate=k * enzyme * ester * _fraction,
                  per_cycle=[move(1, ester, acid), form(1, free)], publish_extent=True)


acid = cell.stock(matrix, "hexanoate", U)
route = HexanoateRelease(enzyme=active, ester=shortened, acid=acid, free=coa, reduced=nadh)
parts: tuple[Component, ...] = (
    route, Access(pool=shortened).named("matrix_hexanoyl_coa_access"),
)
# At fixed C8 oxidation compare k=0 with reference. Every acid retains
# six carbons and releases one free CoA while bypassing MCAD ETF input.
start: dict[Stock, Quantity] = {acid: 0 * U}

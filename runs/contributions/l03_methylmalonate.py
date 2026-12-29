"""MAR03763 names S in the title and R in the equation.
Follow IUBMB EC 3.1.2.17 D = S, the immediate PCC product.
PMC2657357 discusses mammalian HIBCH side activity. Treat as
optional for human matrix HIBCH. No assignment of this reaction
to the decarboxylating dehydrogenase ALDH6A1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_hibch import active, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import d_methylmalonyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MethylmalonylHydrolysis(Component):
    source = (
        "Rat liver D-specific hydrolysis (EC 3.1.2.17). For an optional "
        "human comparison use 0.05/(U T), a tenth the primary HIBCH "
        "coefficient. Default off pending matrix specificity. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    k = parameter(0 / (U * T), nonnegative=True)
    release = cycle(rate=k * enzyme * ester,
                    per_cycle=[move(1, ester, acid), form(1, free)], publish_extent=True)


acid = cell.stock(matrix, "methylmalonate", U)
parts: tuple[Component, ...] = (
    MethylmalonylHydrolysis(enzyme=active, ester=d_methylmalonyl, acid=acid, free=coa),
    Access(pool=d_methylmalonyl).named("matrix_d_methylmalonyl_access"),
)
# One free C4 retains the PCC bicarbonate carbon and diverts a
# thioester from MCEE while returning one CoA to matrix metabolism.
start: dict[Stock, Quantity] = {acid: 0 * U}

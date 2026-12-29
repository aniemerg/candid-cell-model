"""Compare MDH2 message localization at fixed Fy1/Fy3 and varying
CRYZL1. Count two CRYZL1, two PPP1R21 and four GATD1 per free core,
assembled FERRY or message-bound particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_tbck import core
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FerryCore(Component):
    source = (
        "O95825 and PMID 37267906 Fig 1B give Fy2:Fy4:Fy5 = 2:2:4. "
        "Count input stocks in two-protein equivalents without requiring "
        "solution dimers. Pool assembly in one encounter, one T at "
        "unit input stocks as for l05_tbck. Assume a stable core over "
        "the localization pulse. No oxidoreductase reaction inferred."
    )
    scaffold: Stock = reads_amount(U)
    fy4: Stock = reads_amount(U)
    fy5: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * U * T), nonnegative=True)
    complete = cycle(rate=assembly * scaffold * fy4 * fy5 * fy5,
                     per_cycle=[spend(1, scaffold), spend(1, fy4), spend(2, fy5), form(1, product)],
                     publish_extent=True)


fy2, fy4, fy5 = (
    cell.stock(cytosol, name + "_pair_equivalents", U) for name in ("ppp1r21", "cryzl1", "gatd1")
)
build = FerryCore(scaffold=fy2, fy4=fy4, fy5=fy5, product=core)
parts: tuple[Component, ...] = (build,)
start: dict[Stock, Quantity] = {fy2: 0 * U, fy4: 0 * U, fy5: 0 * U}

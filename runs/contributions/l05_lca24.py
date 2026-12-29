"""MAR12272. Use LCA identity from substrate and full product name.
PMC3815633 recombinant UGT2A1 reports similar apparent half scales
for both positions (~102 micromolar). Borrow only the Vmax ratio
305.2/685.0 from the same preparation to scale the 1/T 3-O route.
The 24-acyl estimate is imprecise. Ignore Hill curvature and use
one bound state with common donor midpoint 1 U. Each branch returns
one site and UDP, so count LCA across held, free and both products.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l05_lca3 import held, active, lumen, udp


class LithocholateAcylTransfer(Component):
    source = __doc__
    product: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    transfer = parameter((305.2 / 685.0) / T, nonnegative=True)
    conjugate = cycle(
        rate=transfer * held * lumen / (1 * U + lumen),
        per_cycle=[spend(1, held), spend(1, lumen), form(1, active),
                   form(1, product), form(1, udp)], publish_extent=True,
    )


product = cell.stock(cytosol, "er_lca_24_glucuronide", U)
reaction = LithocholateAcylTransfer(
    product=product,
    held=held,
    active=active,
    lumen=lumen,
    udp=udp,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    product: 0 * U,
}

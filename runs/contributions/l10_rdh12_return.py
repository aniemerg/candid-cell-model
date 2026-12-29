"""Compare ALDH1A3 substrate supply across NADP inputs at fixed free
all-trans-retinol and optional ER RDH12. RBP1-bound retinol stays
unavailable. Include the opposing l11_rdh12 reduction in both the
retinoid and NADP(H) balances.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol
from runs.contributions.l11_rdh12 import active


class RetinolOxidation(Component):
    source = (
        "MAR06630 Q96NR8. Purified human enzyme PMID 15865448 "
        "all-trans-retinol Km 0.40 micromolar at l11_rdh12 scale "
        "10 micromolar/U. Use oxidation to reduction turnover ratio "
        "27:36 per minute with reduction set to 1/T. Assume NADP "
        "half scale equals NADPH, NADPH competes, protons buffered "
        "and oxidative occupancy too small to alter reduction law."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(0.75 / T, nonnegative=True)
    km = parameter(0.04 * U, within=(0.001, 1000))
    oxidize = cycle(
        rate=turnover * enzyme * alcohol / (km + alcohol)
             * oxidized / (0.12 * U + oxidized + reduced),
        per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)], publish_extent=True,
    )


route = RetinolOxidation(enzyme=active, alcohol=retinol, aldehyde=retinal, oxidized=nadp, reduced=nadph).named("rdh12_return_retinoloxidation")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}

"""Human-GEM MAR08439. EC 1.5.8.4 and PMID 27486859 support
free formaldehyde when THF is absent. Keep FAD bound and route
two electrons to the same ETF as l09_dmgdh. Preserve the original
THF-coupled limb. Limit this comparison to dilute THF and keep
free formaldehyde in a separate matrix pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_dmgdh import active, dmg, sarcosine, thf
from runs.contributions.l10_etf import oxidized, radical
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class UntrappedDemethylation(Component):
    source = (
        "Borrow the 0.2 ETF encounter coefficient at zero THF. "
        "Let untrapped output halve by 0.1 U "
        "THF as an assumed competition scale against direct capture. "
        "Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    folate: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    k = parameter(0.2 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=k * enzyme * substrate * acceptor / (1 + folate / (0.1 * U)),
        per_cycle=[move(1, substrate, product), move(2, acceptor, reduced), form(1, carbon)],
        publish_extent=True,
    )


carbon = cell.stock(matrix, "formaldehyde", U)
parts: tuple[Component, ...] = (
    UntrappedDemethylation(enzyme=active, substrate=dmg, product=sarcosine, folate=thf,
                           carbon=carbon, acceptor=oxidized, reduced=radical),
)
# At fixed BHMT input vary THF. The sum of the two extents gives
# sarcosine supply, but only the THF-coupled extent feeds MTHFD2L.
start: dict[Stock, Quantity] = {carbon: 0 * U}

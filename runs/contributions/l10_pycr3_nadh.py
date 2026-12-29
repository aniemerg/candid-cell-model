"""Human-GEM MAR03835. Extend l05_pycr3 in its dilute donor regime.
Compare proline charging and remaining NADH for LDH at matched P5C.
A single proline costs one P5C and one reducing equivalent regardless
of donor. Use the parallel rate laws when the sum of donor/Km ratios
is small or when only one donor is present. They omit mutual inhibition
and will overestimate capacity if both donors saturate PYCR3.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_pycr3 import active, p5c
from runs.contributions.l06_ldh4 import nadh, nad
from runs.contributions.l06_pat1 import free
from runs.contributions.l09_turnover import Access


class NADHProlineReduction(Component):
    source = (
        "Q53H96 PMID 36414121 Table 1 at 400 µM L-P5C, recombinant "
        "PYCR3 apparent NADH Km 192 µM and kcat 235/s vs NADPH 70/s. "
        "Transfer ratio to l05_pycr3 1/T and assume 100 µM/U, "
        "separable 1 U P5C midpoint and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter((235 / 70) / T, nonnegative=True)
    km = parameter(1.92 * U, within=(0.001, 1000))
    reduce = cycle(
        rate=turnover * enzyme * precursor / (1 * U + precursor) * donor / (km + donor),
        per_cycle=[move(1, precursor, product), move(1, donor, spent)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    NADHProlineReduction(enzyme=active, precursor=p5c, product=free, donor=nadh, spent=nad),
    Access(pool=p5c).named("cytosolic_p5c_access"),
)
start: dict[Stock, Quantity] = {}

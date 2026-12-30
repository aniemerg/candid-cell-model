"""Human-GEM MAR08441 is l03_chdh. Resolve its next use with
matrix P49419. PMID 20207735 Table 1 purified human ALDH7A1,
betaine aldehyde Km 41.1 micromolar and Vmax 101.4 nmol NADH/min/mg.
Adopt 100 micromolar/U and nonanal reference 364.9 of l11_aldh7a1.
Select dilute betaine aldehyde well below 0.411 U so its reciprocal
occupancy effect on the original reactions is negligible. NAD
competition remains explicit. Buffer water and acid equivalents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l03_chdh import aldehyde
from runs.contributions.l11_aldh7a1 import enzyme, allysine, nonanal, nad, nadh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class BetaineFormation(Component):
    source = (
        "Assume oxidation yields betaine. Borrow linear NAD dependence "
        "and nonanal and aminoadipate semialdehyde competition terms "
        "from the shared matrix enzyme. One NADH per aldehyde."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    k = parameter((101.4 / 364.9) / (U * T), nonnegative=True)
    _target = substrate / (0.411 * U)
    _sites = 1 + _target + other / (0.285 * U) + amino / (1.69 * U)
    convert = cycle(rate=k * enzyme * oxidized * _target / _sites,
                    per_cycle=[move(1, substrate, product), move(1, oxidized, reduced)],
                    publish_extent=True)


betaine = cell.stock(matrix, "betaine", U)
parts: tuple[Component, ...] = (
    BetaineFormation(enzyme=enzyme, substrate=aldehyde, other=nonanal, amino=allysine,
                     product=betaine, oxidized=nad, reduced=nadh),
)
# At equal SLC25A48 supply vary nonanal. Each CHDH turnover leaves
# one aldehyde or betaine and delivers one QH2 to complex III.
start: dict[Stock, Quantity] = {betaine: 0 * U}

parts = (*parts, *shared_draws(betaine))

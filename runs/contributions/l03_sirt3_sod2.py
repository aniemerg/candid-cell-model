"""R-HSA-5688289. Select SOD2 Lys68, PMID 21566644 human cells.
Keep a partially active acetylated matrix cohort with both Mn states.
Assume only resting sites are accessible to SIRT3 and return to the
unmodified Mn(III) pool. Ignore reacetylation during the pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_sirt3 import sirt, nad, nam, acetyl_adpr
from runs.contributions.l03_sod2 import Dismutation, radical, rest, oxygen, peroxide, loss
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SiteDeacetylation(Component):
    source = (
        "Borrow ACSS1 SIRT3 unit substrate and NAD midpoints and "
        "0.4/T turnover. Assume dilute client competition through "
        "NAD alone, with buffered water and protons."
    )
    enzyme: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    nicotinamide: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    k = parameter(0.4 / T, nonnegative=True)
    remove = cycle(rate=k * enzyme * modified / (1 * U + modified) * donor / (1 * U + donor),
                   per_cycle=[move(1, modified, product), move(1, donor, released), form(1, nicotinamide)],
                   publish_extent=True)


oxidized = cell.stock(matrix, "sod2_k68ac_mn3", U)
reduced = cell.stock(matrix, "sod2_k68ac_mn2", U)
# Retain half activity on both steps as a sensitivity choice.
slow = 0.5 / (U * T)
parts: tuple[Component, ...] = (
    SiteDeacetylation(enzyme=sirt, modified=oxidized, product=rest, donor=nad,
                      nicotinamide=nam, released=acetyl_adpr),
    Dismutation(oxidized_site=oxidized, reduced_site=reduced, radical=radical, gas=oxygen,
                product=peroxide, first=slow, second=slow).named("acetyl_sod2"),
    Access(pool=oxidized).named("acetyl_sod2_access"),
    degradation(oxidized, loss, source="Match unmodified SOD2 resting site lifetime."),
)
# Replace resting sites with acetylated sites at equal total Mn.
# Compare peroxide at fixed superoxide. One NAD spent per mark removed.
start: dict[Stock, Quantity] = {oxidized: 0 * U, reduced: 0 * U}

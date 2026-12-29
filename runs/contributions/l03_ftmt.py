"""Q8N4E7 RHEA:11148. Human mitochondrial ferritin, PMID
34343376, supports iron binding and a diferric intermediate.
Count the net four-ion oxidation rather than assigning four
simultaneous ions to one ferroxidase center. Buffer water and H+.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import iron
from runs.contributions.l03_tmlhe import oxygen
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CoreFilling(Component):
    source = (
        "Closed mature cage pulse, one active amount per 24-mer. "
        "Assume two observable four-ion increments per cage over "
        "the pulse, not total mineral capacity. Match FXN demand "
        "of one increment/T at 4 U iron and unit oxygen. Assume "
        "no release or cage turnover on this interval."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    fe: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    nucleate = cycle(
        rate=activity * first * fe * gas,
        per_cycle=[spend(1, first), spend(4, fe), spend(1, gas), form(1, second)],
        publish_extent=True,
    )
    extend = cycle(
        rate=activity * second * fe * gas,
        per_cycle=[spend(1, second), spend(4, fe), spend(1, gas), form(1, complete)],
        publish_extent=True,
    )


empty, four, eight = (
    cell.stock(matrix, f"ftmt_cage_added_{n}_ferric_ions", U) for n in (0, 4, 8)
)
route = CoreFilling(first=empty, second=four, complete=eight, fe=iron, gas=oxygen)
# Compare FECH heme delivery at equal free iron with and without
# cages. New ferric inventory is 4*four + 8*eight in ion units.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {empty: 0 * U, four: 0 * U, eight: 0 * U}

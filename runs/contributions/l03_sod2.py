"""P04179 RHEA:20696. doi:10.1038/s41467-024-50260-w.
Human SOD2 active sites on mature matrix tetramers. Select a small
pulse where product inhibition can be neglected. The reported
>~10^9 M^-1 s^-1 catalytic efficiency is not convertible to U and
T without a matrix radical concentration scale. Buffer protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_txnrd2 import peroxide
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Dismutation(Component):
    source = (
        "One superoxide per half reaction. Use equal illustrative "
        "hazards of 1/T at unit enzyme state. Track the intermediate "
        "reducing equivalent explicitly during short pulses."
    )
    oxidized_site: Stock = reads_amount(U)
    reduced_site: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    reduce_metal = cycle(
        rate=first * oxidized_site * radical,
        per_cycle=[move(1, oxidized_site, reduced_site), spend(1, radical), form(1, gas)], publish_extent=True,
    )
    oxidize_metal = cycle(
        rate=second * reduced_site * radical,
        per_cycle=[move(1, reduced_site, oxidized_site), spend(1, radical), form(1, product)], publish_extent=True,
    )


rest = cell.stock(matrix, "sod2_mn3_sites", U)
reduced = cell.stock(matrix, "sod2_mn2_sites", U)
radical = cell.stock(matrix, "superoxide", U)
route = Dismutation(oxidized_site=rest, reduced_site=reduced, radical=radical, gas=oxygen, product=peroxide)
# PMID 29449567 Data 2 row 4539 nondividing human hepatocytes.
# Mean of 72.494 and 70.33 h for resting site lifetime proxy at
# local 10 min/T. Assume transient reduced sites protected.
loss = 0.693147 / (71.412 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=rest).named("sod2_rest_access"),
    Access(pool=radical).named("matrix_superoxide_access"),
    synthesis(rest, loss * (1 * U), source="Balance resting Mn-loaded sites."),
    degradation(rest, loss, source="Hepatocyte turnover proxy above."),
)
# Compare SOD2 supplies and PRDX3 disulfide formation at fixed input.
# Oxygen formed minus peroxide formed equals change in Mn(II) sites.
start: dict[Stock, Quantity] = {rest: 1 * U, reduced: 0 * U, radical: 0 * U}

"""Optional extracellular spermine pulse with low competing putrescine.
Compare PXDN peroxide use and ammonium availability at equal copper-loaded
AOC1. One nitrogen enters the ammonium pool and three stay in the
monoaldehyde. No cytosolic cleavage or second oxidation implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_aoc1 import active, oxygen, ammonium, px
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExternalPolyamineTurnover(Component):
    source = (
        "Human-GEM MAR06932 RHEA:69149. UniProt P19801 PMID 12072962 "
        "supports lower polyamine activity. Assume one tenth the "
        "l05_aoc1 dilute putrescine coefficient, a comparison scale "
        "only. Buffer water and protonation."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    carbonyl: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    activity = parameter(0.025/(U*U*T), nonnegative=True)
    oxidize = cycle(rate=activity * enzyme * substrate * gas,
                    per_cycle=[spend(1, substrate), spend(1, gas), form(1, carbonyl),
                               form(1, nitrogen), form(1, peroxide)], publish_extent=True)


outside = cell.stock(cytosol, "outside_spermine", U)
product = cell.stock(cytosol, "outside_spermine_monoaldehyde", U)
parts: tuple[Component, ...] = (
    ExternalPolyamineTurnover(enzyme=active, substrate=outside, gas=oxygen, carbonyl=product,
                              nitrogen=ammonium, peroxide=px.peroxide),
)
start: dict[Stock, Quantity] = {outside: 0 * U, product: 0 * U}

"""MAR03454 P40939/P55084. Compete for the same keto C18
as HADHB. Preserve 3S stereochemistry and all three cis bonds.
Forward hydroxyacyl oxidation remains in l03_gamma_linolenate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_gamma_linolenate import hydroxy, keto, sites
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l09_turnover import Access


class KetoReduction(Component):
    source = (
        "Mirror LongHydroxyTransfer activity at equal unit pools as "
        "a neutral reference. Apparent equilibrium for this specific "
        "triene is unknown. Assume buffered H+ and low occupancy."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * keto * donor,
                   per_cycle=[move(1, keto, hydroxy), move(1, donor, spent)], publish_extent=True)


parts: tuple[Component, ...] = (
    KetoReduction(enzyme=sites, keto=keto, hydroxy=hydroxy, donor=nadh, spent=nad),
    Access(pool=keto).named("gamma_linolenate_keto_access"),
)
# At fixed C16 and acetyl-CoA, net condensation followed by reduction
# frees one CoA and one NAD+ per 3S-hydroxy C18 retained.
start: dict[Stock, Quantity] = {}

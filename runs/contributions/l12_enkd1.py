"""Q9H0I2. PMC9066061 reports competition of ENKD1 and CEP97
for CP110 in mammalian ciliogenesis. Resolve competition for free
CP110 including material released after TTBK2-dependent clearance.
Keep intact cap removal with l12_cp110. This isolates recapping
without assigning ENKD1 an independent MPP9 processing reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cp110 import cp110
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CapCompetition(Component):
    source = (
        "One ENKD1 per CP110. Assume the same capture at 1 U in "
        "1 T and 4 T mean residence as l12_cep97 so competition "
        "depends on relative availability without affinity bias."
    )
    competitor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=binding * competitor * partner,
                 per_cycle=[move(1, partner, held), spend(1, competitor)], publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[move(1, held, partner), form(1, competitor)])


free = cell.stock(cytosol, "mobile_enkd1", U)
held = cell.stock(cytosol, "enkd1_cp110", U)
parts: tuple[Component, ...] = (
    CapCompetition(competitor=free, partner=cp110, held=held),
    Access(pool=cp110).named("mobile_cp110_access"),
)
# At fixed CEP97 and MPP9 compare cap capture and NPHP5 access.
# Count CP110 free, here, in the CEP97 pair and both cap forms.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

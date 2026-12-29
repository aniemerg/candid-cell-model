"""R-HSA-9935265. Borrow mouse DXO distributive hydrolysis for
human nuclear 5'-monophosphate RNA. Both tracked decapping reactions
yield this end. Exclude the hydroxyl-end dinucleotide mechanism.

Resolve only the first exonuclease encounter per RNA. Release one
unspecified NMP and a shorter RNA retaining a 5' phosphate. Further
cycles are outside this cohort. Count the complex and shortened state
in each original body balance. Bound DXO is temporarily unavailable
for either cap reaction or free-enzyme turnover. Metal and water
buffered. No nucleotide identity or immediate salvage assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_dxo as nad, l04_dxo_cap as guanine
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class FirstExcision(Component):
    source = "Assume 1 T encounter at unit enzyme and 1 T catalysis, matching deNADding scale."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    nmp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * substrate,
                 per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    excise = cycle(rate=turnover * held,
                   per_cycle=[move(1, held, shorter), form(1, enzyme), form(1, nmp)],
                   publish_extent=True)


nmp = cell.stock(nucleus, "dxo_released_nmp", U)
nad_bound = cell.stock(nucleus, "dxo_bound_denadded_body", U)
nad_trimmed = cell.stock(nucleus, "dxo_trimmed_denadded_body", U)
cap_bound = cell.stock(nucleus, "dxo_bound_gpppa_body", U)
cap_trimmed = cell.stock(nucleus, "dxo_trimmed_gpppa_body", U)
parts: tuple[Component, ...] = (
    Access(pool=nad.active).named("nuclear_dxo_access"),
    FirstExcision(enzyme=nad.active, substrate=nad.shortened, held=nad_bound,
                  shorter=nad_trimmed, nmp=nmp).named("dxo_nad_excision"),
    FirstExcision(enzyme=nad.active, substrate=guanine.residual, held=cap_bound,
                  shorter=cap_trimmed, nmp=nmp).named("dxo_gpppa_excision"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nmp, nad_bound, nad_trimmed, cap_bound, cap_trimmed)}

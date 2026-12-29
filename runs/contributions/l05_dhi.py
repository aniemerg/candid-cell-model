"""Human-GEM MAR12024 RHEA:33516. Resolve TYR activity on
the luminal melanosome face used by l06_tyr. Follow DHI from
spontaneous dopachrome rearrangement in l05_dct, separate from
the DHICA branch (PMC5855855). Model a committed two-substrate
turnover, without asserting simultaneous occupancy of two sites.

At equal L-DOPA vary DCT and compare free TYR, DOPA oxidation
and GPR143 binding. One oxygen gives two indole-5,6-quinones
with water buffered. Count committed enzyme once and two C8 units
per commitment. Stop before heterogeneous pigment polymerization.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dct import dhi
from runs.contributions.l06_tyr import acid, active, melanosome, oxygen
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class IndoleOxidation(Component):
    source = (
        "Borrow DOPA 1/T turnover, 1 U O2 and acid scales. Assume "
        "1 U DHI midpoint for effective capture of a two-equivalent "
        "batch. Bound enzyme is unavailable to DOPA or free-site loss."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / T, nonnegative=True)
    chemistry = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * substrate / (1 * U + substrate),
                 per_cycle=[move(1, enzyme, committed), spend(2, substrate)])
    oxidize = cycle(
        rate=chemistry * committed * oxygen / (1 * U + oxygen) / (1 + acid / (1 * U)),
        per_cycle=[move(1, committed, enzyme), spend(1, oxygen), form(2, product)], publish_extent=True,
    )


held = cell.stock(melanosome, "tyr_dhi_committed", U)
quinone = cell.stock(melanosome, "indole_5_6_quinone", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("free_melanosomal_tyr_access"),
    IndoleOxidation(enzyme=active, substrate=dhi, committed=held, oxygen=oxygen, acid=acid, product=quinone),
)
start: dict[Stock, Quantity] = {held: 0 * U, quinone: 0 * U}

"""Q6J272 UniProtKB 2026_04 assigns a flagellar doublet inner
protein at intra-tubulin interfaces by similarity. Model a growing
flagellar segment only. Test incorporation during local gap closure,
without inferring a separate nucleator or changing motor kinetics.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import cargo
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_saxo1 import exposed, lost
from runs.nuclear_inventory import cell


class InterfaceClosure(Component):
    source = (
        "Assume one CIMIP2A complement per track equivalent. "
        "Use the CIMIP2B encounter at 1 T for unit inputs, but "
        "reserve the vacancy on contact. Assume equal 1/T closure "
        "and abort. Retained counts incorporation through later "
        "shedding as well as material still on the doublet."
    )
    gap: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    stage = cycle(rate=binding * gap * delivered * free,
                  per_cycle=[move(1, gap, staged), spend(1, delivered), spend(1, free)])
    abort = cycle(rate=release * staged,
                  per_cycle=[move(1, staged, gap), form(1, delivered), form(1, free)])
    seal = cycle(rate=closure * staged,
                 per_cycle=[move(1, staged, intact), form(1, retained)], publish_extent=True)


free, staged, retained = (cell.stock(cilium, name, U) for name in (
    "free_cimip2a", "cimip2a_tubulin_gap", "incorporated_cimip2a",
))
parts: tuple[Component, ...] = (
    InterfaceClosure(gap=lost, delivered=cargo, free=free, staged=staged, intact=exposed, retained=retained),
    Access(pool=staged).named("cimip2a_gap_access"),
)
# Compare direct IFT74 repair at equal delivery. Include staged once
# each in track capacity, CIMIP2A and delivered tubulin balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, staged, retained)}

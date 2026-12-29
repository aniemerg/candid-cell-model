"""Human-GEM MAR04184, P51687 and PMC2841525. Use the explicit
IMS sulfite and sulfate in l01_gphn in place of GEM's cytosolic
boundary. Keep their UCP5/6 transport separate. Resolve the two
one-electron transfers after sulfite oxidation. Lump internal
heme transfer into each step and buffer water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_gphn import oxidized
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import oxidized_c, reduced_c
from runs.contributions.l10_suox import reduced, spent


class SulfiteOxidaseReturn(Component):
    source = (
        "Assume common Mo(V) after one electron leaves. Apply "
        "the sulfite priming unit encounter scale to each heme-mediated "
        "transfer without assigning a rate to internal rearrangement. "
        "Retain the short-pulse enzyme cohort loaded through GPHN."
    )
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    donate = cycle(rate=first * four * ferric,
                   per_cycle=[move(1, four, five), move(1, ferric, ferrous)], publish_extent=True)
    reset = cycle(rate=second * five * ferric,
                  per_cycle=[move(1, five, six), move(1, ferric, ferrous)], publish_extent=True)


# Ferric cytochrome c returned by complex IV competes between SUOX
# and III. Count the initial Mo(IV) tracer as two stored electrons
# per site, Mo(V) as one. Only the sulfite step produces sulfate.
parts: tuple[Component, ...] = (
    SulfiteOxidaseReturn(four=reduced, five=spent, six=oxidized, ferric=oxidized_c, ferrous=reduced_c),
    Access(pool=reduced).named("suox_reduced_access"),
    Access(pool=oxidized_c).named("ferricytochrome_c_access"),
)
start: dict[Stock, Quantity] = {}

"""Q6IPR1 LYRM5 PMID 27499296. Restrict deflavination to
oxidized unmodified human ETF. Assume structural AMP remains with
the ETFA:ETFB dimer (PDB 1EFV). No flavin hydrolysis or electron
transfer. The free FAD pool also serves SDHAF2-dependent loading.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l10_etf import oxidized
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class FlavinRemoval(Component):
    source = (
        "Reserve a single ETFRF1 per dimer. Use the unit pairing "
        "time of ETF maturation for engagement, one T for release "
        "and unit FAD association as in ETF loading. Assume free "
        "reloading is possible. Closed regulator pulse."
    )
    regulator: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    flavin: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * regulator * holo,
                 per_cycle=[move(1, holo, held), spend(1, regulator)])
    remove = cycle(rate=release * held,
                   per_cycle=[move(1, held, empty), form(1, flavin), form(1, regulator)],
                   publish_extent=True)
    restore = cycle(rate=encounter * empty * flavin,
                    per_cycle=[move(1, empty, holo), spend(1, flavin)], publish_extent=True)


factor, held, empty = (
    cell.stock(matrix, name, U) for name in (
        "available_etfrf1", "etfrf1_oxidized_etf", "deflavinated_etf_with_amp",
    )
)
parts: tuple[Component, ...] = (
    FlavinRemoval(regulator=factor, holo=oxidized, held=held, empty=empty, flavin=inside),
)
# At limiting matrix FAD vary ETFRF1 with apo SDHA. Compare MCAD
# turnover with complex II assembly. Held retains one FAD and
# one regulator. Empty retains both ETF chains but cannot accept
# reducing equivalents until reloaded.
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, held, empty)}

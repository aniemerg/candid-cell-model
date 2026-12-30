"""Q6IPR1 LYRM5 PMID 27499296. Restrict deflavination to
oxidized unmodified human ETF. Assume structural AMP remains with
the ETFA:ETFB dimer (PDB 1EFV). No flavin hydrolysis or electron
transfer. The free FAD pool also serves SDHAF2-dependent loading.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l10_acp import free as acp_free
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


class CarrierPairing(Component):
    source = (
        "Measured interaction, PMID 27499296 (the paper already cited above): "
        "ETFRF1/LYRM5 is one of the LYR-motif proteins that bind the acylated "
        "mitochondrial acyl carrier protein NDUFAB1, and LYR proteins need "
        "that partner to act. So the ACP-bound pair, not the bare chain, is "
        "the regulator that deflavinates ETF below - the treatment l03_lyrm4 "
        "already gives ISD11, drawing on the one carrier pool of l10_acp and "
        "its single share policy there. Borrowed from that module: the "
        "1/(U T) association and the 1/T release. Assumed: one carrier per "
        "regulator, and that the pair survives a deflavination cycle, so the "
        "regulator returned by remove below comes back paired. The carrier is "
        "retained, not consumed. Implemented, not executed."
    )
    chain: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    join = cycle(rate=association * chain * carrier,
                 per_cycle=[move(1, chain, pair), spend(1, carrier)], publish_extent=True)
    separate = cycle(rate=release * pair,
                     per_cycle=[move(1, pair, chain), form(1, carrier)])


factor, held, empty, paired = (
    cell.stock(matrix, name, U) for name in (
        "available_etfrf1", "etfrf1_oxidized_etf", "deflavinated_etf_with_amp",
        "etfrf1_acyl_carrier_pair",
    )
)
parts: tuple[Component, ...] = (
    FlavinRemoval(regulator=paired, holo=oxidized, held=held, empty=empty, flavin=inside),
    CarrierPairing(chain=factor, carrier=acp_free, pair=paired),
)
# At limiting matrix FAD vary ETFRF1 with apo SDHA. Compare MCAD
# turnover with complex II assembly. Held retains one FAD and
# one regulator. Empty retains both ETF chains but cannot accept
# reducing equivalents until reloaded.
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, held, empty, paired)}

parts = (*parts, *shared_draws(paired))

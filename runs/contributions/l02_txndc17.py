"""Q9BRA2 PMC3259766 shows TRP14 reduction of the intersubunit
LC8 disulfide. Track a cytosolic oxidized LC8 dimer cohort earmarked
for dynein-1 assembly. Require reduction before entry as a limiting
case, without inferring that oxidation blocks every LC8 interaction.
Neither ciliary nor AMBRA1 anchor pools are assigned to this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dync1i1 import lc8
from runs.contributions.l09_ctns import reduced, oxidized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LightChainReduction(Component):
    source = (
        "Match cytosolic cystine 1/(U T) disulfide exchange for "
        "a neutral competition comparison. One TRP14 dithiol per "
        "interchain bridge. l09_ctns owns TXNRD1-dependent recovery."
    )
    dithiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    crosslinked: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(rate=activity * dithiol * crosslinked,
                   per_cycle=[move(1, dithiol, disulfide), move(1, crosslinked, ready)],
                   publish_extent=True)


crosslinked = cell.stock(cytosol, "dynein1_lc8_dimer_disulfide", U)
parts: tuple[Component, ...] = (
    LightChainReduction(dithiol=reduced, disulfide=oxidized, crosslinked=crosslinked, ready=lc8),
)
# Substitute oxidized dimers for the ready input. Compare dynein-1
# completion and cysteine production. Two LC8 chains per dimer
# throughout, one oxidized TRP14 returned per dimer processed.
start: dict[Stock, Quantity] = {crosslinked: 0 * U}

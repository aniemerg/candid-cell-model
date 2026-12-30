'Human Complex Portal CPX-6404, complex-9606.tsv line 827. bZIP transcription factor complex, ATF1-NFIL3. ATF1 P18846 x1, NFIL3 Q16649 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 28186491, 12871976, 20102225, 1655749, 23661758.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown.
# How does this pair affect the availability of ATF1 for BACH1 pairing? Record only the pair
# and its release. Do not assign a promoter, action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 10 T mean time scale before competing draws.
# Free NFIL3 starts at 0.2 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.02 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_6402 import right as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-6404, complex-9606.tsv line 827. bZIP transcription factor complex, ATF1-NFIL3. ATF1 P18846 x1, NFIL3 Q16649 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 28186491, 12871976, 20102225, 1655749, 23661758. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_nfil3", U)
pair = cell.stock(nucleus, "cpx_6404_atf1_nfil3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6404_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_6404_free_chain_access"),
    synthesis(right, 0.02 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.2 * U,
    pair: 0 * U,
}

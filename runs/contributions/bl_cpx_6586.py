'Human Complex Portal CPX-6586, complex-9606.tsv line 893. bZIP transcription factor complex, ATF5-CEBPA. CEBPA P49715 x1, ATF5 Q9Y2D1 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 28186491, 23661758.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Restrict CEBPA to the nuclear p42
# translation product as an explicit isoform assumption.
# How does this pair affect the availability of p42 CEBPA for CDK2 binding? Record only the
# pair and its release. Do not assign a promoter, action on DNA or a specific downstream
# target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 8.33 T mean time scale before competing draws.
# Free ATF5 starts at 1 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T. Supply
# combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_cebpa import p42 as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-6586, complex-9606.tsv line 893. bZIP transcription factor complex, ATF5-CEBPA. CEBPA P49715 x1, ATF5 Q9Y2D1 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 28186491, 23661758. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.12 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_atf5", U)
pair = cell.stock(nucleus, "cpx_6586_cebpa_atf5", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6586_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_6586_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 1 * U,
    pair: 0 * U,
}

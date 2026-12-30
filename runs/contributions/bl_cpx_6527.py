'Human Complex Portal CPX-6527, complex-9606.tsv line 873. bZIP transcription factor complex, ATF4-CEBPG. ATF4 P18848 x1, CEBPG P53567 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491, 28566324.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Follow l04_atf4_fos and assume rapid
# exchange of cytosol-indexed ATF4 with the nucleus.
# How does this pair affect the availability of ATF4 for the c-Fos pair? Record only the pair
# and its release. Do not assign a promoter, action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 4 T mean time scale before competing draws.
# Free CEBPG starts at 1 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T. Supply
# combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_atf4_nfe2l2 import factor as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-6527, complex-9606.tsv line 873. bZIP transcription factor complex, ATF4-CEBPG. ATF4 P18848 x1, CEBPG P53567 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491, 28566324. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.25 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_cebpg", U)
pair = cell.stock(nucleus, "cpx_6527_atf4_cebpg", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6527_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_6527_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 1 * U,
    pair: 0 * U,
}

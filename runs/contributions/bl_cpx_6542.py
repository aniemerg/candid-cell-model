'Human Complex Portal CPX-6542, complex-9606.tsv line 877. bZIP transcription factor complex, ATF4-CREBZF. ATF4 P18848 x1, CREBZF Q9NS37 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 16343488, 23661758, 28186491, 28566324.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Follow l04_atf4_fos and assume rapid
# exchange of cytosol-indexed ATF4 with the nucleus.
# How does this pair affect the availability of ATF4 for the c-Fos pair? Record only the pair
# and its release. Do not assign a promoter, action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.6 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 8.33 T mean time scale before competing draws.
# Free CREBZF starts at 0.6 U. Its assumed 0.04/T loss gives a free mean lifetime of 25 T.
# Supply combines synthesis, maturation and delivery at 0.08 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_atf4_nfe2l2 import factor as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-6542, complex-9606.tsv line 877. bZIP transcription factor complex, ATF4-CREBZF. ATF4 P18848 x1, CREBZF Q9NS37 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 16343488, 23661758, 28186491, 28566324. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.12 / T, nonnegative=True)
    scale = parameter(0.6 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_crebzf", U)
pair = cell.stock(nucleus, "cpx_6542_atf4_crebzf", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6542_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_6542_free_chain_access"),
    synthesis(right, 0.08 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.04 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.6 * U,
    pair: 0 * U,
}

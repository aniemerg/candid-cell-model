'Human Complex Portal CPX-26518, complex-9606.tsv line 1878. RUNX-CBFB transcription factor complex, RUNX1 variant. RUNX1 Q01196 x1, CBFB Q13951 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20483917, 10856244, 11276260.'

# A free RUNX1 chain and core-binding factor beta form an unliganded nuclear pair. Restrict
# this to an explicit soluble CBFB fraction, separate from implicit partners at occupied sites.
# The pair temporarily withholds RUNX1 from the existing NOTCH4 or EP300 route. Treat release
# before those encounters as an assumption. No requirement for release in vivo or promoter
# preference is inferred.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 20 T mean time scale before competing draws.
# Free CBFB starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T. Supply
# combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_runx1_notch4 import factor as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-26518, complex-9606.tsv line 1878. RUNX-CBFB transcription factor complex, RUNX1 variant. RUNX1 Q01196 x1, CBFB Q13951 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20483917, 10856244, 11276260. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_cbfb", U)
pair = cell.stock(nucleus, "cpx_26518_runx1_cbfb", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_26518_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_26518_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
}

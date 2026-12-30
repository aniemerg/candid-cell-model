'Human Complex Portal CPX-6094, complex-9606.tsv line 675. HOXD10-Geminin transcriptional repressor complex. GMNN O75496 x1, HOXD10 P28358 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 14973489.'

# Free nuclear geminin pairs with HOXD10. Use the one-to-one contact described for this
# developmental context, without assigning other geminin binding states.
# Every pair occupies a GMNN unit available for MCIDAS or GMNC binding. HOXD10 promoter effects
# are outside this model.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 5 T mean time scale before competing draws.
# Free HOXD10 starts at 0.6 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_gmnc import gmnn as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-6094, complex-9606.tsv line 675. HOXD10-Geminin transcriptional repressor complex. GMNN O75496 x1, HOXD10 P28358 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 14973489. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_hoxd10", U)
pair = cell.stock(nucleus, "cpx_6094_gmnn_hoxd10", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6094_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_6094_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.6 * U,
    pair: 0 * U,
}

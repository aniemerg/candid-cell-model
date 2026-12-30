'Human Complex Portal CPX-2014, complex-9606.tsv line 2050. Cyclin D1-CDK6 complex. CCND1 P24385 x1, CDK6 Q00534 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 8114739.'

# Free nuclear cyclin D1 can recruit CDK6 outside the existing D1 and CDK4 cohort.
# Cyclin D1 in this pair is unavailable for AR binding and for displacement of acetylated
# RUNX3. Do not transfer the CDK4 activity law to unprimed CDK6.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 12.5 T mean time scale before competing draws.
# Free CDK6 starts at 0.4 U. Its assumed 0.015/T loss gives a free mean lifetime of 66.7 T.
# Supply combines synthesis, maturation and delivery at 0.02 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_ccnd1_ar import free as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-2014, complex-9606.tsv line 2050. Cyclin D1-CDK6 complex. CCND1 P24385 x1, CDK6 Q00534 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 8114739. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.12 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_cdk6", U)
pair = cell.stock(nucleus, "cpx_2014_ccnd1_cdk6", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_2014_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_2014_free_chain_access"),
    synthesis(right, 0.02 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.015 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.4 * U,
    pair: 0 * U,
}

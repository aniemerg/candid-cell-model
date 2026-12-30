'Human Complex Portal CPX-10798, complex-9606.tsv line 1650. GPSM2-INSC complex. GPSM2 P81274 x1, INSC Q1MX18 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 22074847, 22171003, 16458856.'

# One free INSC and one free GPSM2 make a pre-cortical complex. Count GPSM2 once across this
# pair, the GNAI1-GDP pair and the two-chain equivalent in each cortical NuMA docking set.
# Assume binding before GNAI1 capture can divert GPSM2 temporarily. Subsequent handoff, ternary
# contacts and any change of spindle angle are unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.8 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 16.7 T mean time scale before competing draws.
# Free INSC starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T. Supply
# combines synthesis, maturation and delivery at 0.08 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gpsm2 import gpsm2 as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-10798, complex-9606.tsv line 1650. GPSM2-INSC complex. GPSM2 P81274 x1, INSC Q1MX18 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 22074847, 22171003, 16458856. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.06 / T, nonnegative=True)
    scale = parameter(0.8 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(cytosol, "free_insc", U)
pair = cell.stock(cytosol, "cpx_10798_gpsm2_insc", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_10798_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_10798_free_chain_access"),
    synthesis(right, 0.08 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
}

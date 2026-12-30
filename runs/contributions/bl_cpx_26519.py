'Human Complex Portal CPX-26519, complex-9606.tsv line 1879. RUNX-CBFB transcription factor complex, RUNX2 variant. RUNX2 Q13950 x1, CBFB Q13951 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20591170, 20483917, 11276260.'

# A free RUNX2 chain and core-binding factor beta form an unliganded nuclear pair. Restrict
# this to an explicit soluble CBFB fraction, separate from implicit partners at occupied sites.
# The pair temporarily withholds RUNX2 from the existing SKP2 route. Treat release before those
# encounters as an assumption. No requirement for release in vivo or promoter preference is
# inferred.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1.2 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 6.67 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_26518 import right as right
from runs.contributions.l09_runx2_skp2 import nuclear as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-26519, complex-9606.tsv line 1879. RUNX-CBFB transcription factor complex, RUNX2 variant. RUNX2 Q13950 x1, CBFB Q13951 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20591170, 20483917, 11276260. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    scale = parameter(1.2 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_26519_runx2_cbfb", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_26519_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}

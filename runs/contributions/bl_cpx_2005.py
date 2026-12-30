'Human Complex Portal CPX-2005, complex-9606.tsv line 2041. Cyclin A1-CDK2 complex. CDK2 P24941 x1, CCNA1 P78396 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion).'

# Alternative A1 and CDK2 pair by paralogy. One nuclear cyclin A1 is temporarily unavailable to
# CDK1 while one CDK2 is unavailable to cyclin E1.
# Resolve the binding event only. No activation-loop phosphorylation or downstream substrate
# activity is inferred.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 20 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_cdk2 import cdk2 as left
from runs.contributions.l06_ccna1_cdk1 import cyclin as right
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-2005, complex-9606.tsv line 2041. Cyclin A1-CDK2 complex. CDK2 P24941 x1, CCNA1 P78396 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.1 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2005_cdk2_ccna1", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_2005_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}

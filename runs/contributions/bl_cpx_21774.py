'Human Complex Portal CPX-21774, complex-9606.tsv line 1677. GPSM1-INSC complex. INSC Q1MX18 x1, GPSM1 Q86YR5 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 16458856, 22171003, 22074847, 39580365.'

# Restrict this inferred alternative to the one-exposed-site regime of l09_gpsm1. Each
# accessible GPR site then accounts for one intact available GPSM1. Multiple exposed sites per
# chain would require explicit occupancy states.
# Assume INSC-bound GPSM1 is unavailable to capture GNAI1-GDP or GNAI2-GDP until release. GPSM2
# competes for the same INSC. This is a sequestration assumption, without evidence for
# exclusion at a common physical binding site.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_10798 import right as right
from runs.contributions.l09_gpsm1 import sites as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-21774, complex-9606.tsv line 1677. GPSM1-INSC complex. INSC Q1MX18 x1, GPSM1 Q86YR5 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 16458856, 22171003, 22074847, 39580365. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(cytosol, "cpx_21774_gpsm1_insc", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_21774_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}

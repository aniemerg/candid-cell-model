'Human Complex Portal CPX-2786, complex-9606.tsv line 2395. CRL4-DCAF7 E3 ubiquitin ligase complex, CUL4B variant. DCAF7 P61962 x1, RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 16949367.'

# One intact DDB1 and DCAF7 pair may recruit CUL4B and RBX1 instead of CUL4A and RBX1. Both
# compete for the pair from CPX-2785. This scaffold also supports the nuclear CRBN complex.
# Release restores the pair and the preactivated scaffold.
# Human GO annotation 329704 GO:0005654 IDA GO_REF:0000052 (2026-05-21) motivates a nuclear
# DCAF7 fraction. Cytosolic distribution, assembly order, client selection and substrate
# transfer remain unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.05 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.
# Assume bound copies remain protected from turnover over the modeled interval. Dissociation
# returns their components for reuse.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_2785 import pair as left
from runs.contributions.l09_crbn import cul4b as right
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-2786, complex-9606.tsv line 2395. CRL4-DCAF7 E3 ubiquitin ligase complex, CUL4B variant. DCAF7 P61962 x1, RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 16949367. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    scale = parameter(0.05 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2786_ddb1_dcaf7_cul4b_rbx1", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_2786_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}

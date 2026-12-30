'Human Complex Portal CPX-26697, complex-9606.tsv line 1971. UPF core mRNA surveillance complex, UPF3A variant. UPF1 Q92900 x1, UPF3A Q9H1J1 x1, UPF2 Q9HAU5 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 31131562, 19859661, 35640974, 19503078, 27040500.'

# Unloaded surveillance core. One UPF1 joins one existing UPF2 and UPF3A pair. One trimer
# returns the intact pair and UPF1. This is a provisional assembly order.
# Can an RNA-free core withhold UPF1 from SMG1C docking and the protected pair from the
# junction handoff? Do not infer a catalytic event or an RNA fate.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_smg1 import upf1 as left
from runs.contributions.l04_upf3a_stability import pair as right
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-26697, complex-9606.tsv line 1971. UPF core mRNA surveillance complex, UPF3A variant. UPF1 Q92900 x1, UPF3A Q9H1J1 x1, UPF2 Q9HAU5 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 31131562, 19859661, 35640974, 19503078, 27040500. Assumed limited kinetics in U and T.'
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


pair = cell.stock(cytosol, "cpx_26697_upf1_upf2_upf3a", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_26697_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}

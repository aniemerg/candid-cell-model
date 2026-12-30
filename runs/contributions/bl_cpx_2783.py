'Human Complex Portal CPX-2783, complex-9606.tsv line 2392. CRL4-DCAF5 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DCAF5 Q96JK2 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 29691401, 30442713.'

# Assume DDB1 recruits DCAF5 before binding a preactivated CUL4B and RBX1 scaffold. The
# scaffold retains its activation state. The DDB1 module order follows l09_cand1_cul4
# provisionally.
# DCAF5 is shared with the CUL4A route for exposed DNMT1. The same nuclear DDB1 supplies both
# cullin paralogs. No substrate recruitment or transfer is inferred from scaffold occupancy.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The first two inputs form one intermediate. It binds one unit of the last input. Each release
# reverses the most recent step, with equal first-order rates assumed for lack of separate
# estimates.
# Assume bound copies remain protected from turnover over the modeled interval. Dissociation
# returns their components for reuse.
# Assume dilute association at completion.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_crbn import cul4b as third
from runs.contributions.l09_crbn import ddb1 as left
from runs.contributions.l09_phf20l1 import receptor as right
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-2783, complex-9606.tsv line 2392. CRL4-DCAF5 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DCAF5 Q96JK2 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 29691401, 30442713. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(0.4 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    release = parameter(0.08 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    completion = parameter(0.3 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third,
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2783_intermediate", U)
assembled = cell.stock(nucleus, "cpx_2783_complete", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_2783_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_2783_intermediate_access"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    assembled: 0 * U,
}

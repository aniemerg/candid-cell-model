'Human Complex Portal CPX-648, complex-9606.tsv line 207. CRL4-DDB2 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DDB2 Q92466 x1. ECO:0005543(biological system reconstruction evidence by experimental evidence from mixed species used in manual assertion). Entry references, PMIDs 22118460.'

# Assume DDB1 recruits DDB2 before binding a preactivated CUL4B and RBX1 scaffold. The scaffold
# retains its activation state. The DDB1 module order follows l09_cand1_cul4 provisionally.
# DDB2 also binds CUL4A and can be displaced from that complex by DCAF6. Evidence for the CUL4B
# assignment comes from mixed species. The same nuclear DDB1 supplies both cullin paralogs. No
# substrate recruitment or transfer is inferred from scaffold occupancy.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The first two inputs form one intermediate. It binds one unit of the last input. Each release
# reverses the most recent step, with equal first-order rates assumed for lack of separate
# estimates.
# Assume bound copies remain protected from turnover over the modeled interval. Dissociation
# returns their components for reuse.
# Assume finite encounter capacity at completion.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_crbn import cul4b as third
from runs.contributions.l09_crbn import ddb1 as left
from runs.contributions.l09_dcaf6 import ddb2 as right
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-648, complex-9606.tsv line 207. CRL4-DDB2 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DDB2 Q92466 x1. ECO:0005543(biological system reconstruction evidence by experimental evidence from mixed species used in manual assertion). Entry references, PMIDs 22118460. Assumed limited kinetics in U and T.'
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
    release = parameter(0.05 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    scale = parameter(0.5 * U, within=(0.05, 5))
    completion = parameter(0.25 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third / (1 + (pair + third) / scale),
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_648_intermediate", U)
assembled = cell.stock(nucleus, "cpx_648_complete", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_648_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_648_intermediate_access"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    assembled: 0 * U,
}

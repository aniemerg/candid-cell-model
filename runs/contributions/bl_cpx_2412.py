'Human Complex Portal CPX-2412, complex-9606.tsv line 2210. CRL4-DCAF14 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, PHIP Q8WWQ0 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 16949367, 33503431, 30018425.'

# Assume DDB1 recruits PHIP before binding a preactivated CUL4B and RBX1 scaffold. The scaffold
# retains its activation state. The DDB1 module order follows l09_cand1_cul4 provisionally.
# As in l07_phip, only docked PHIP enters. Each intermediate and tetramer retains one reader
# slot. Release returns the occupied slot to docked PHIP. The same nuclear DDB1 supplies both
# cullin paralogs. No substrate recruitment or transfer is inferred from scaffold occupancy.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The first two inputs form one intermediate. It binds one unit of the last input. Each release
# reverses the most recent step, with equal first-order rates assumed for lack of separate
# estimates.
# Assume finite encounter capacity at completion.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_phip import docked as right
from runs.contributions.l09_crbn import cul4b as third
from runs.contributions.l09_crbn import ddb1 as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-2412, complex-9606.tsv line 2210. CRL4-DCAF14 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, PHIP Q8WWQ0 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 16949367, 33503431, 30018425. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(0.6 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    release = parameter(0.1 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    scale = parameter(0.5 * U, within=(0.05, 5))
    completion = parameter(0.8 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third / (1 + (pair + third) / scale),
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2412_intermediate", U)
assembled = cell.stock(nucleus, "cpx_2412_complete", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_2412_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_2412_intermediate_access"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    assembled: 0 * U,
}

'Human Complex Portal CPX-26698, complex-9606.tsv line 1972. UPF core mRNA surveillance complex, UPF3B variant. UPF1 Q92900 x1, UPF3B Q9BZI7 x1, UPF2 Q9HAU5 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 31131562, 19859661, 35640974, 19503078, 27040500.'

# UPF2 binds UPF3B before UPF1 recruitment in this assumed RNA-free route. Complex Portal
# describes UPF3A and UPF3B competing for UPF2. PMID 35451084 supports paralog redundancy in
# human cells.
# The binary state also withholds UPF3B from junction selection. The complete core draws on
# UPF1 available for SMG1C docking and the corresponding UPF3A core. No ATP turnover or message
# selection is assigned to this unladen state.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The first two inputs form one intermediate. It binds one unit of the last input. Each release
# reverses the most recent step, with equal first-order rates assumed for lack of separate
# estimates.
# Assume finite encounter capacity at completion.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_smg1 import upf1 as third
from runs.contributions.l05_upf3a import upf2 as left
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_upf3b import upf3b as right
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-26698, complex-9606.tsv line 1972. UPF core mRNA surveillance complex, UPF3B variant. UPF1 Q92900 x1, UPF3B Q9BZI7 x1, UPF2 Q9HAU5 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 31131562, 19859661, 35640974, 19503078, 27040500. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(0.2 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    release = parameter(0.1 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    scale = parameter(1 * U, within=(0.05, 5))
    completion = parameter(0.1 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third / (1 + (pair + third) / scale),
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
    )


pair = cell.stock(cytosol, "cpx_26698_intermediate", U)
assembled = cell.stock(cytosol, "cpx_26698_complete", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_26698_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_26698_intermediate_access"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    assembled: 0 * U,
}

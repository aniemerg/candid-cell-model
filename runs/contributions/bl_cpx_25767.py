'Human Complex Portal CPX-25767, complex-9606.tsv line 1764. Prefoldin co-chaperone complex. PFDN6 O15212 x1, PFDN1 O60925 x1, VBP1 P61758 x1, PFDN5 Q99471 x1, PDRG1 Q9NUG6 x1, PFDN2 Q9UHV9 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 32699605, 38532014, 38498526, 34761191.'

# Alternative prefoldin. One preformed four-chain core receives PFDN1 then PDRG1, giving a
# hexamer with two alpha and four beta subunits. This order is assumed by analogy with the
# canonical core of l02_pfdn1.
# The five-chain intermediate competes with canonical PFDN4 closure for core and PFDN1.
# Completion draws PDRG1 away from URI1 and PAQosome assembly. The alternative hexamer has no
# assigned canonical client activity.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The first two inputs form one intermediate. It binds one unit of the last input. Each release
# reverses the most recent step, with equal first-order rates assumed for lack of separate
# estimates.
# Assume dilute association at completion.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_pfdn1 import core as left
from runs.contributions.l02_pfdn1 import one as right
from runs.contributions.l02_uri1 import pdrg as third
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-25767, complex-9606.tsv line 1764. Prefoldin co-chaperone complex. PFDN6 O15212 x1, PFDN1 O60925 x1, VBP1 P61758 x1, PFDN5 Q99471 x1, PDRG1 Q9NUG6 x1, PFDN2 Q9UHV9 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 32699605, 38532014, 38498526, 34761191. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    release = parameter(0.02 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    completion = parameter(0.08 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third,
        per_cycle=[spend(1, pair), spend(1, third), form(1, assembled)],
        publish_extent=True,
    )
    reopen = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, pair), form(1, third)], publish_extent=True,
    )


pair = cell.stock(cytosol, "cpx_25767_intermediate", U)
assembled = cell.stock(cytosol, "cpx_25767_complete", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    assembled=assembled,
).named("cpx_25767_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_25767_intermediate_access"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    assembled: 0 * U,
}

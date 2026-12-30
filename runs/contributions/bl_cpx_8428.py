'Human Complex Portal CPX-8428, complex-9606.tsv line 1358. ZNT2-ZNT3 proton-coupled zinc antiporter complex. SLC30A3 Q99726 x1, SLC30A2 Q9BRI3 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 33485965, 21548772, 25657003.'

# ZnT2 and ZnT3 form a vesicular zinc transporter. Assume a common lysosomal membrane cohort,
# with each input counting one protomer. Only the ZnT2 and ZnT4 entry specifies this location
# directly.
# Pairing removes protomers from the competing ZnT routes. Count delivered ZnT2 once, following
# l09b_znt2_znt10. Any ZnT2 held here cannot independently transport zinc.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Borrow l08_zinc low-load exchange. Each retained heterodimer moves one zinc inward for two
# lysosomal protons outward. Coupling and 0.5/(U² T) activity are provisional.
# Dissociation returns both original membrane protomers for competing partnerships.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_zinc as zinc
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_znt3_znt10 import znt3 as right
from runs.contributions.l11_ap3 import delivered as left
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-8428, complex-9606.tsv line 1358. ZNT2-ZNT3 proton-coupled zinc antiporter complex. SLC30A3 Q99726 x1, SLC30A2 Q9BRI3 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 33485965, 21548772, 25657003. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    scale = parameter(0.8 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(lysosome, "cpx_8428_lysosomal_zn_carrier", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_8428_assembly")
parts: tuple[Component, ...] = (
    route,
    zinc.ZincAntiport(carrier=pair, mobile=zinc.mobile, stored=zinc.stored,
                      acid=zinc.acid, displaced=zinc.displaced).named("cpx_8428_antiport"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}

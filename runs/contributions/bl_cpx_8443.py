'Human Complex Portal CPX-8443, complex-9606.tsv line 1363. ZNT3-ZNT4 proton-coupled zinc antiporter complex. SLC30A4 O14863 x1, SLC30A3 Q99726 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 26728129, 25657003, 33485965, 21548772.'

# ZnT3 and ZnT4 form a vesicular zinc transporter. Assume a common lysosomal membrane cohort,
# with each input counting one protomer. Only the ZnT2 and ZnT4 entry specifies this location
# directly.
# Pairing removes protomers from the competing ZnT routes. Count delivered ZnT2 once, following
# l09b_znt2_znt10. Any ZnT2 held here cannot independently transport zinc.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Borrow l08_zinc low-load exchange. Each retained heterodimer moves one zinc inward for two
# lysosomal protons outward. Coupling and 0.5/(U² T) activity are provisional.
# Assume whole-carrier retirement, losing both protomers.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_zinc as zinc
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_znt3_znt10 import znt3 as left
from runs.contributions.l11_znt4 import subunits as right
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Assembly(Component):
    source = 'Human Complex Portal CPX-8443, complex-9606.tsv line 1363. ZNT3-ZNT4 proton-coupled zinc antiporter complex. SLC30A4 O14863 x1, SLC30A3 Q99726 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 26728129, 25657003, 33485965, 21548772. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.12 / (U * T), nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )


pair = cell.stock(lysosome, "cpx_8443_lysosomal_zn_carrier", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_8443_assembly")
parts: tuple[Component, ...] = (
    route,
    degradation(pair, 0.08 / T,
                source="Assumed first-order retirement of the intact transporter."),
    zinc.ZincAntiport(carrier=pair, mobile=zinc.mobile, stored=zinc.stored,
                      acid=zinc.acid, displaced=zinc.displaced).named("cpx_8443_antiport"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}

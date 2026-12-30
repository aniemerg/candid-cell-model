'Human Complex Portal CPX-1819, complex-9606.tsv line 611. Integrin alphav-beta1 complex. ITGB1 P05556 x1, ITGAV P06756 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042.'

# Assume folded integrin chains associate in the ER before COPII transport, following beta1
# integrin work (PMC3085436). Transfer to other beta chains is provisional. ER, Golgi and
# surface states use cytosol-indexed bookkeeping.
# The receptor competes with beta5 and beta8 for alpha V and with alpha11 for beta1. Supply the
# receptor able to engage talin and retained DPP.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count one alpha and one beta chain through delivery and any ligation, plus one coat
# equivalent in the loaded state. Transport rates come from l11_copii.
# Only the uncoated ER pair can dissociate.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l02_dspp import receptor as surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_av_export import alpha as left
from runs.contributions.l12_itga11_export import beta as right
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-1819, complex-9606.tsv line 611. Integrin alphav-beta1 complex. ITGB1 P05556 x1, ITGAV P06756 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


loaded = cell.stock(cytosol, "cpx_1819_loaded", U)
outbound = cell.stock(cytosol, "cpx_1819_outbound", U)
golgi = cell.stock(cytosol, "cpx_1819_golgi", U)
pair = cell.stock(cytosol, "cpx_1819_er_receptor", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_1819_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_1819_precoat_access"),
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1819_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("cpx_1819_delivery"),
)
start: dict[Stock, Quantity] = {
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    pair: 0 * U,
}

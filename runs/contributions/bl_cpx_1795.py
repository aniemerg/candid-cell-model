'Human Complex Portal CPX-1795, complex-9606.tsv line 567. Integrin alphav-beta3 complex. ITGB3 P05106 x1, ITGAV P06756 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042.'

# Assume folded integrin chains associate in the ER before COPII transport, following beta1
# integrin work (PMC3085436). Transfer to other beta chains is provisional. ER, Golgi and
# surface states use cytosol-indexed bookkeeping.
# Alpha V is also required for beta5 and beta8 export. Feed the unmarked receptor available for
# tenascin and talin, preserving the separate premarked cohort.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count one alpha and one beta chain through delivery and any ligation, plus one coat
# equivalent in the loaded state. Transport rates come from l11_copii.
# Assume stable association throughout the export pulse.
# Free ITGB3 starts at 0.2 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l02_tenascin import receptor as surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_av_export import alpha as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-1795, complex-9606.tsv line 567. Integrin alphav-beta3 complex. ITGB3 P05106 x1, ITGAV P06756 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.1 / (U * T), nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )


right = cell.stock(cytosol, "er_itgb3", U)
loaded = cell.stock(cytosol, "cpx_1795_loaded", U)
outbound = cell.stock(cytosol, "cpx_1795_outbound", U)
golgi = cell.stock(cytosol, "cpx_1795_golgi", U)
pair = cell.stock(cytosol, "cpx_1795_er_receptor", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_1795_assembly")
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1795_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("cpx_1795_delivery"),
    Access(pool=right).named("cpx_1795_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.2 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    pair: 0 * U,
}

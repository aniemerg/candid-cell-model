'Human Complex Portal CPX-1802, complex-9606.tsv line 604. Integrin alpha4-beta1 complex. ITGB1 P05556 x1, ITGA4 P13612 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042, 30819933.'

# Assume folded integrin chains associate in the ER before COPII transport, following beta1
# integrin work (PMC3085436). Transfer to other beta chains is provisional. ER, Golgi and
# surface states use cytosol-indexed bookkeeping.
# Alpha4 competes with collagen receptors for beta1 before export. Supply the unoccupied JAM2
# and JAM3 patch receptor.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count one alpha and one beta chain through delivery and any ligation, plus one coat
# equivalent in the loaded state. Transport rates come from l11_copii.
# Only the uncoated ER pair can dissociate.
# Free ITGA4 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_jam2 import receptor as surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_itga11_export import beta as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-1802, complex-9606.tsv line 604. Integrin alpha4-beta1 complex. ITGB1 P05556 x1, ITGA4 P13612 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042, 30819933. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(cytosol, "er_itga4", U)
loaded = cell.stock(cytosol, "cpx_1802_loaded", U)
outbound = cell.stock(cytosol, "cpx_1802_outbound", U)
golgi = cell.stock(cytosol, "cpx_1802_golgi", U)
pair = cell.stock(cytosol, "cpx_1802_er_receptor", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_1802_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_1802_precoat_access"),
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1802_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("cpx_1802_delivery"),
    Access(pool=right).named("cpx_1802_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    pair: 0 * U,
}

'Human Complex Portal CPX-1794, complex-9606.tsv line 566. Integrin alpha5-beta1 complex. ITGB1 P05556 x1, ITGA5 P08648 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042.'

# Assume folded integrin chains associate in the ER before COPII transport, following beta1
# integrin work (PMC3085436). Transfer to other beta chains is provisional. ER, Golgi and
# surface states use cytosol-indexed bookkeeping.
# Use the alpha5 assignment of l11_iqsec1 and l12_kif1c for the shared beta1 tail. Beyond
# delivery the generic tail does not distinguish alpha subunits. The ITGA5 transcription
# reporter is not coding supply.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count one alpha and one beta chain through delivery and any ligation, plus one coat
# equivalent in the loaded state. Transport rates come from l11_copii.
# Assume stable association throughout the export pulse.
# Free ITGA5 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_itga11_export import beta as left
from runs.contributions.l12_krit1 import tail as surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-1794, complex-9606.tsv line 566. Integrin alpha5-beta1 complex. ITGB1 P05556 x1, ITGA5 P08648 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )


right = cell.stock(cytosol, "er_itga5", U)
loaded = cell.stock(cytosol, "cpx_1794_loaded", U)
outbound = cell.stock(cytosol, "cpx_1794_outbound", U)
golgi = cell.stock(cytosol, "cpx_1794_golgi", U)
pair = cell.stock(cytosol, "cpx_1794_er_receptor", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_1794_assembly")
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1794_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("cpx_1794_delivery"),
    Access(pool=right).named("cpx_1794_free_chain_access"),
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

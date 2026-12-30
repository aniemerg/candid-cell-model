'Human Complex Portal CPX-1797, complex-9606.tsv line 569. Integrin alpha3-beta1 complex. ITGB1 P05556 x1, ITGA3 P26006 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 19693543, 12297042.'

# Assume folded integrin chains associate in the ER before COPII transport, following beta1
# integrin work (PMC3085436). Transfer to other beta chains is provisional. ER, Golgi and
# surface states use cytosol-indexed bookkeeping.
# Select laminin-332 as an exposed laminin ligand for this epithelial alpha3beta1 cohort.
# Epiligrin is identified in the entry. Binding after talin recruitment is an assumption.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count one alpha and one beta chain through delivery and any ligation, plus one coat
# equivalent in the loaded state. Transport rates come from l11_copii.
# Only the uncoated ER pair can dissociate.
# Borrow l12_krit1 talin attachment and l02_integrin_ii matrix contact rates. One talin remains
# attached until release from one laminin-332 trimer.
# Free ITGA3 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions import l12_krit1 as tail
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_laminin332 import secreted as matrix
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_itga11_export import beta as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-1797, complex-9606.tsv line 569. Integrin alpha3-beta1 complex. ITGB1 P05556 x1, ITGA3 P26006 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 19693543, 12297042. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.02 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(cytosol, "er_itga3", U)
loaded = cell.stock(cytosol, "cpx_1797_loaded", U)
outbound = cell.stock(cytosol, "cpx_1797_outbound", U)
golgi = cell.stock(cytosol, "cpx_1797_golgi", U)
surface = cell.stock(cytosol, "cpx_1797_surface", U)
attached = cell.stock(cytosol, "cpx_1797_attached", U)
ligated = cell.stock(cytosol, "cpx_1797_ligated", U)
pair = cell.stock(cytosol, "cpx_1797_er_receptor", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_1797_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_1797_precoat_access"),
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1797_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("cpx_1797_delivery"),
    Access(pool=attached).named("cpx_1797_attached_access"),
    tail.TalinAttachment(tracks=tail.filament, tail=surface, talin=tail.talin,
                         attached=attached).named("cpx_1797_talin"),
    MatrixContact(receptor=attached, matrix=matrix,
                  bound=ligated).named("cpx_1797_ln332"),
    Access(pool=right).named("cpx_1797_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    surface: 0 * U,
    attached: 0 * U,
    ligated: 0 * U,
    pair: 0 * U,
}

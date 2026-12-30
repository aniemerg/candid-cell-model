'Human Complex Portal CPX-1803, complex-9606.tsv line 605. Integrin alpha6-beta1 complex. ITGB1 P05556 x1, ITGA6 P23229 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042.'

# Assume folded integrin chains associate in the ER before COPII transport, following beta1
# integrin work (PMC3085436). Transfer to other beta chains is provisional. ER, Golgi and
# surface states use cytosol-indexed bookkeeping.
# Alpha6 competes with beta4 pairing in l01_itgb4_export. PMID 16413178 reports laminin-332
# recognition. Keep this new epithelial cohort separate from preassigned beta1 tails.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count one alpha and one beta chain through delivery and any ligation, plus one coat
# equivalent in the loaded state. Transport rates come from l11_copii.
# Assume stable association throughout the export pulse.
# Borrow l12_krit1 talin attachment and l02_integrin_ii matrix contact rates. One talin remains
# attached until release from one laminin-332 trimer.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions import l12_krit1 as tail
from runs.contributions.l01_itgb4_export import alpha as right
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_laminin332 import secreted as matrix
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_itga11_export import beta as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-1803, complex-9606.tsv line 605. Integrin alpha6-beta1 complex. ITGB1 P05556 x1, ITGA6 P23229 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19693543, 12297042. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )


loaded = cell.stock(cytosol, "cpx_1803_loaded", U)
outbound = cell.stock(cytosol, "cpx_1803_outbound", U)
golgi = cell.stock(cytosol, "cpx_1803_golgi", U)
surface = cell.stock(cytosol, "cpx_1803_surface", U)
attached = cell.stock(cytosol, "cpx_1803_attached", U)
ligated = cell.stock(cytosol, "cpx_1803_ligated", U)
pair = cell.stock(cytosol, "cpx_1803_er_receptor", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_1803_assembly")
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1803_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("cpx_1803_delivery"),
    Access(pool=attached).named("cpx_1803_attached_access"),
    tail.TalinAttachment(tracks=tail.filament, tail=surface, talin=tail.talin,
                         attached=attached).named("cpx_1803_talin"),
    MatrixContact(receptor=attached, matrix=matrix,
                  bound=ligated).named("cpx_1803_ln332"),
)
start: dict[Stock, Quantity] = {
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    surface: 0 * U,
    attached: 0 * U,
    ligated: 0 * U,
    pair: 0 * U,
}

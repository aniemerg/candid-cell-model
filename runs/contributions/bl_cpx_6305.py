'Human Complex Portal CPX-6305, complex-9606.tsv line 804. ATP8B4-CDC50A P4-ATPase complex. ATP8B4 Q8TF62 x1, CDC50A Q9NV96 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 27458383, 20961850, 30509129, 26567335, 25315773.'

# ATP8B4 and CDC50A assemble in the ER before transport to the surface. PMID 20947505 supports
# association and increased surface localization with CDC50A. The alternative CDC50B
# association in l11b_atp8b4_cdc50b is disputed.
# Both routes use the same ATP8B4 chain and coat. CDC50A is also needed by ATP10A. Leave lipid
# substrate and transport unresolved. Borrow the 10 T surface lifetime of the CDC50B cohort.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count one alpha and one beta chain through delivery and any ligation, plus one coat
# equivalent in the loaded state. Transport rates come from l11_copii.
# Only the uncoated ER pair can dissociate.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l08_atp10a import partner as right
from runs.contributions.l09_turnover import Access
from runs.contributions.l11b_atp8b4_cdc50b import chain as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Assembly(Component):
    source = 'Human Complex Portal CPX-6305, complex-9606.tsv line 804. ATP8B4-CDC50A P4-ATPase complex. ATP8B4 Q8TF62 x1, CDC50A Q9NV96 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 27458383, 20961850, 30509129, 26567335, 25315773. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


loaded = cell.stock(cytosol, "cpx_6305_loaded", U)
outbound = cell.stock(cytosol, "cpx_6305_outbound", U)
golgi = cell.stock(cytosol, "cpx_6305_golgi", U)
surface = cell.stock(cytosol, "cpx_6305_surface", U)
pair = cell.stock(cytosol, "cpx_6305_er_receptor", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6305_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_6305_precoat_access"),
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_6305_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("cpx_6305_delivery"),
    degradation(surface, 0.1 / T, source="Borrow 10 T intact surface-pair lifetime."),
)
start: dict[Stock, Quantity] = {
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    surface: 0 * U,
    pair: 0 * U,
}

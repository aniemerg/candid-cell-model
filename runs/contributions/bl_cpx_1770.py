'Human Complex Portal CPX-1770, complex-9606.tsv line 513. Laminin-111 complex. LAMB1 P07942 x1, LAMC1 P11047 x1, LAMA1 P25391 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17453709.'

# ER laminin-111 formation supplies soluble laminin for occupation of the existing nidogen and
# adhesion route. PMID 9294185 motivates beta and gamma association before alpha capture. As in
# l11_copii the secretory stages use cytosol-indexed bookkeeping.
# LAMA1 is shared with laminin-121. The beta and gamma pair also supplies laminin-211 and 511.
# Reversal can only occur before coat loading. Delivery enters the existing soluble ligand
# cohort of l12_laminin111 without an additional ligand start or loss.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Borrow the single reusable COPII allocation and transport rates of l11_copii. Each
# transported trimer retains one alpha, beta and gamma chain. Existing nidogen capture now sees
# freshly secreted ligand.
# Assume finite encounter capacity at completion.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.bl_cpx_1772 import right as right
from runs.contributions.l05_laminin211 import paired as left
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin111 import laminin as secreted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-1770, complex-9606.tsv line 513. Laminin-111 complex. LAMB1 P07942 x1, LAMC1 P11047 x1, LAMA1 P25391 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17453709. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, trimer)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * trimer,
        per_cycle=[spend(1, trimer), form(1, left), form(1, right)], publish_extent=True,
    )


loaded = cell.stock(cytosol, "cpx_1770_loaded", U)
outbound = cell.stock(cytosol, "cpx_1770_outbound", U)
golgi = cell.stock(cytosol, "cpx_1770_golgi", U)
trimer = cell.stock(cytosol, "cpx_1770_er_trimer", U)
route = Assembly(
    left=left, right=right, trimer=trimer,
).named("cpx_1770_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=trimer).named("cpx_1770_precoat_access"),
    coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1770_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("cpx_1770_secretion"),
)
start: dict[Stock, Quantity] = {
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    trimer: 0 * U,
}

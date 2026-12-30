'Human Complex Portal CPX-7843, complex-9606.tsv line 1189. Retromer complex, VPS26B variant. VPS26B Q4G0F5 x1, VPS35 Q96QK1 x1, VPS29 Q9UBQ0 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 17891154, 11102511, 30072228.'

# Resolve reversible assembly of the existing VPS26B retromer. Only unloaded trimers
# dissociate. The preassembled input and its WLS, AVPR2 and sorting routes retain their
# existing starts and kinetics. Separate unbound chains represent additional availability,
# excluding the VPS29 already present in Retriever.
# Assume VPS35 and VPS29 share a binary intermediate. VPS26A can draw from that same
# intermediate. PMID 21920005 motivates separate paralog accounting. No common affinity or M6PR
# cargo is assumed.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for VPS35, VPS29,
# VPS26B. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_vps26b import free as complete
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-7843, complex-9606.tsv line 1189. Retromer complex, VPS26B variant. VPS26B Q4G0F5 x1, VPS35 Q96QK1 x1, VPS29 Q9UBQ0 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 17891154, 11102511, 30072228. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


vps35 = cell.stock(cytosol, "free_vps35", U)
vps29 = cell.stock(cytosol, "free_vps29", U)
vps26b = cell.stock(cytosol, "free_vps26b", U)
core = cell.stock(cytosol, "cpx_7843_core", U)
parts: tuple[Component, ...] = (
    Access(pool=vps35).named("cpx_7843_vps35_access"),
    synthesis(vps35, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(vps35, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=vps29).named("cpx_7843_vps29_access"),
    synthesis(vps29, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(vps29, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=vps26b).named("cpx_7843_vps26b_access"),
    synthesis(vps26b, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(vps26b, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=core).named("cpx_7843_core_access"),
    Contact(left=vps35, right=vps29, joined=core).named("cpx_7843_core_contact"),
    Contact(left=core, right=vps26b, joined=complete,
            on_rate=0.2 / (U * T)).named("cpx_7843_complete_contact"),
)
start: dict[Stock, Quantity] = {
    vps35: 1 * U,
    vps29: 1 * U,
    vps26b: 1 * U,
    core: 0 * U,
}

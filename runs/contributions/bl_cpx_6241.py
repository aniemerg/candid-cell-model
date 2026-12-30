'Human Complex Portal CPX-6241, complex-9606.tsv line 772. CHEVI tethering complex. VPS33B Q9H267 x1, VIPAS39 Q9H9C1 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 29778605, 27555442, 23918659.'

# One VPS33B and one VIPAS39 form an endosomal CHEVI tether. PMID 23918659 and GO:0005768
# support the endosomal location. Keep this pair distinct from VPS33A in HOPS.
# The human VPS33B AP-3 binding annotation GO:0035651 is transferred by orthology, PMID
# 19010779. Conditionally expose that contact on the intact pair. Assume one empty AP-3 site is
# held during docking and returns on release. While occupied, it cannot capture the ZnT2
# precursor. No cargo identity, productive fusion or direction of change in trafficking is
# assigned to CHEVI.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for VPS33B,
# VIPAS39. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap3 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-6241, complex-9606.tsv line 772. CHEVI tethering complex. VPS33B Q9H267 x1, VIPAS39 Q9H9C1 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 29778605, 27555442, 23918659. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


vps33b = cell.stock(cytosol, "free_vps33b", U)
vipas39 = cell.stock(cytosol, "free_vipas39", U)
complete = cell.stock(cytosol, "cpx_6241_complete", U)
docked = cell.stock(cytosol, "cpx_6241_ap3", U)
parts: tuple[Component, ...] = (
    Access(pool=vps33b).named("cpx_6241_vps33b_access"),
    synthesis(vps33b, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(vps33b, 0.1 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=vipas39).named("cpx_6241_vipas39_access"),
    synthesis(vipas39, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(vipas39, 0.1 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=complete).named("cpx_6241_complete_access"),
    Contact(left=vps33b, right=vipas39, joined=complete).named("cpx_6241_complete_contact"),
    Contact(left=complete, right=sites, joined=docked,
            on_rate=0.2 / (U * T),
            off_rate=0.4 / T).named("cpx_6241_ap3"),
)
start: dict[Stock, Quantity] = {
    vps33b: 0.5 * U,
    vipas39: 0.5 * U,
    complete: 0 * U,
    docked: 0 * U,
}

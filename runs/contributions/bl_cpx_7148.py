'Human Complex Portal CPX-7148, complex-9606.tsv line 1057. ESCRT-I complex, VPS37D-MVB12A variant. VPS37D Q86XT2 x1, MVB12A Q96EY5 x1, TSG101 Q99816 x1, VPS28 Q9UK41 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 32424346, 17145965, 18005716.'

# Endosomal ESCRT-I with VPS37D and MVB12A. UniProt Q86XT2, PMIDs 18005716 and 22405001. The
# roster is inferred by paralogy. Membership of one assembly does not establish a direct
# interface.
# Reserve the first two constituents as a set before recruiting VPS28 and then TSG101. Assume
# reversible release at each stage. This competes with UBAP1-dependent cargo transfer and MGRN1
# recruitment of TSG101. Leave variant-specific cargo assignment unresolved. Do not replenish
# the conditional VPS28 pulse or the pre-existing adaptor inputs.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for VPS37D. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_mvb12a import client as tsg101
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps28 import vps28 as vps28
from runs.contributions.l09_vps37c import mvb as mvb12a
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-7148, complex-9606.tsv line 1057. ESCRT-I complex, VPS37D-MVB12A variant. VPS37D Q86XT2 x1, MVB12A Q96EY5 x1, TSG101 Q99816 x1, VPS28 Q9UK41 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 32424346, 17145965, 18005716. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


vps37d = cell.stock(cytosol, "free_vps37d", U)
pair = cell.stock(cytosol, "cpx_7148_pair", U)
trio = cell.stock(cytosol, "cpx_7148_trio", U)
complete = cell.stock(cytosol, "cpx_7148_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=vps37d).named("cpx_7148_vps37d_access"),
    synthesis(vps37d, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(vps37d, 0.1 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=pair).named("cpx_7148_pair_access"),
    Contact(left=vps37d, right=mvb12a, joined=pair).named("cpx_7148_pair_contact"),
    Access(pool=trio).named("cpx_7148_trio_access"),
    Contact(left=pair, right=vps28, joined=trio).named("cpx_7148_trio_contact"),
    Contact(left=trio, right=tsg101, joined=complete,
            on_rate=0.2 / (U * T)).named("cpx_7148_complete_contact"),
)
start: dict[Stock, Quantity] = {
    vps37d: 0.5 * U,
    pair: 0 * U,
    trio: 0 * U,
    complete: 0 * U,
}

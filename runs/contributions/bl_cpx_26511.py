'Human Complex Portal CPX-26511, complex-9606.tsv line 1877. Protein geranylgeranyltransferase type III complex. RABGGTB P53611 x1, PTAR1 Q7Z6K3 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 32128853.'

# PTAR1 and RABGGTA compete for free RABGGTB. PTAR1 binding populates the active GGTase-III
# already used for YKT6 geranylgeranylation. PMIDs 32128853 and 33035318 support that reaction.
# Use the conditional beta subunit, GGPP, farnesylated YKT6 and Q-SNARE inputs without a new
# pulse. This corrects the beta exclusivity assumption in l12_rabggt_dimer. Existing
# active-enzyme loss retires both chains. Only dissociation restores both free subunits. No
# additional step consumes donor or product here.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for PTAR1. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ykt6 import enzyme as complete
from runs.contributions.l12_rabggt_dimer import beta as beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-26511, complex-9606.tsv line 1877. Protein geranylgeranyltransferase type III complex. RABGGTB P53611 x1, PTAR1 Q7Z6K3 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 32128853. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


ptar1 = cell.stock(cytosol, "free_ptar1", U)
parts: tuple[Component, ...] = (
    Access(pool=ptar1).named("cpx_26511_ptar1_access"),
    synthesis(ptar1, 0.02 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ptar1, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Contact(left=beta, right=ptar1, joined=complete).named("cpx_26511_complete_contact"),
)
start: dict[Stock, Quantity] = {
    ptar1: 0.4 * U,
}

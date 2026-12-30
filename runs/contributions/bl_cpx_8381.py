'Human Complex Portal CPX-8381, complex-9606.tsv line 1348. ZNT1 proton-coupled zinc antiporter homodimer. SLC30A1 Q9Y6M5 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31471319, 33485965.'

# Pair free ZnT1 protomers directly into the existing active surface dimer of l08_znt1. Human
# structural evidence PMIDs 39422023 and 39111308 supports the proton-dependent transporter.
# No second surface pulse, transport law or mature loss. The preassembled cohort has zero
# initial amount and zero supply. Bound protomers leave together on its existing loss. Only
# disassembly returns two free protomers, each available for another pairing.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for SLC30A1. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_znt1 import active as complete
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-8381, complex-9606.tsv line 1348. ZNT1 proton-coupled zinc antiporter homodimer. SLC30A1 Q9Y6M5 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31471319, 33485965. Reversible bookkeeping contacts, assumed rates in U and T.'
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


class SymmetricContact(Component):
    source = "Two identical units per assembled pair. Count unordered encounters once."
    single: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


slc30a1 = cell.stock(cytosol, "free_slc30a1", U)
parts: tuple[Component, ...] = (
    Access(pool=slc30a1).named("cpx_8381_slc30a1_access"),
    synthesis(slc30a1, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(slc30a1, 0.1 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    SymmetricContact(single=slc30a1, joined=complete).named("cpx_8381_complete_contact"),
)
start: dict[Stock, Quantity] = {
    slc30a1: 0.5 * U,
}

'Human Complex Portal CPX-8095, complex-9606.tsv line 1266. VCP-FAF1 AAA ATPase complex. VCP P55072 x6, FAF1 Q9UNN5 x3. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 28819009, 21645854, 21739474.'

# Up to three FAF1 bind a preformed VCP hexamer. One, two or three occupied sites keep the same
# hexamer out of UFD1-NPL4 recruitment, SVIP retention and gp78 docking.
# Three exchangeable positions are a counting assumption. Occupancy gives 3, 2, 1 available
# positions and 1, 2, 3 opportunities for loss. A different final per-site association allows
# cooperativity. Only the donor-free VCP and FAF1 complex is counted. The effective FAF1
# condition in the distinct UFD1-NPL4 motor of l09_vcp remains unchanged. No new ATP or
# extraction flux.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for FAF1. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import hexamer as hexamer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-8095, complex-9606.tsv line 1266. VCP-FAF1 AAA ATPase complex. VCP P55072 x6, FAF1 Q9UNN5 x3. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 28819009, 21645854, 21739474. Reversible bookkeeping contacts, assumed rates in U and T.'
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


faf1 = cell.stock(cytosol, "free_faf1", U)
first = cell.stock(cytosol, "cpx_8095_first", U)
second = cell.stock(cytosol, "cpx_8095_second", U)
complete = cell.stock(cytosol, "cpx_8095_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=faf1).named("cpx_8095_faf1_access"),
    synthesis(faf1, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(faf1, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=first).named("cpx_8095_first_access"),
    Contact(left=hexamer, right=faf1, joined=first,
            on_rate=3 * 0.2 / (U * T), off_rate=1 * 0.2 / T).named("cpx_8095_first_contact"),
    Access(pool=second).named("cpx_8095_second_access"),
    Contact(left=first, right=faf1, joined=second,
            on_rate=2 * 0.2 / (U * T), off_rate=2 * 0.2 / T).named("cpx_8095_second_contact"),
    Contact(left=second, right=faf1, joined=complete,
            on_rate=1 * 0.2 / (U * T), off_rate=3 * 0.2 / T).named("cpx_8095_complete_contact"),
)
start: dict[Stock, Quantity] = {
    faf1: 1 * U,
    first: 0 * U,
    second: 0 * U,
    complete: 0 * U,
}

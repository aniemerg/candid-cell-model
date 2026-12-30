'Human Complex Portal CPX-8407, complex-9606.tsv line 1351. ZNT1-ZNT2 proton-coupled zinc antiporter complex. SLC30A2 Q9BRI3 x1, SLC30A1 Q9Y6M5 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 26728129, 33485965.'

# One ZnT1 associates with one sorting-competent ZnT2. PMIDs 26728129 and 33485965 and
# GO:0005886 motivate a plasma membrane cohort. Assume rapid recycling of endosomal ZnT2 before
# AP-3 capture, with return to the precursor state on dissociation. Never spend a lysosomal
# ZnT2 unit as a surface precursor.
# Borrow l08_znt1 proton dependence and a two-proton debit per exported zinc. Two sites per
# heterodimer and activity relative to homodimers are illustrative. Assume inward proton drive,
# charging the extracellular proton pool. The same exchangeable zinc feeds ZIP4 and vesicular
# routes.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_znt1 as surface
from runs.contributions.bl_cpx_8381 import slc30a1 as slc30a1
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap3 import precursor as znt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-8407, complex-9606.tsv line 1351. ZNT1-ZNT2 proton-coupled zinc antiporter complex. SLC30A2 Q9BRI3 x1, SLC30A1 Q9Y6M5 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 26728129, 33485965. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


complete = cell.stock(cytosol, "cpx_8407_complete", U)
parts: tuple[Component, ...] = (
    Contact(left=slc30a1, right=znt2, joined=complete).named("cpx_8407_complete_contact"),
    surface.SurfaceZincExport(dimer=complete, free=surface.mobile, bath=surface.outside,
                              donor=surface.h_out, spent=surface.h_in,
                              turnover=0.4 / T).named("cpx_8407_export"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
}

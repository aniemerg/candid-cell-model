'Human Complex Portal CPX-1072, complex-9606.tsv line 1410. RISC-loading complex, PRKRA variant. PRKRA O75569 x1, DICER1 Q9UPY3 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661684.'

# One PRKRA associates with one RNA-free DICER1. Treat free DICER1 as able to exchange implicit
# partners before capture. Occupancy competes with the unassigned partner route and the tRNA
# pathway of l06_dicer_trna.
# PMIDs 20932845 and 38261114 motivate use of the same endogenous pre-let-7 cohort. A bound
# precursor holds one full pair until hydrolysis, restoring the intact pair and yielding one
# duplex and one loop. Water and metal are buffered. No change to target selection, guide
# loading or transcript production is assumed.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for PRKRA. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_dicer as endogenous
from runs.contributions.l04_dicer import active as dicer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-1072, complex-9606.tsv line 1410. RISC-loading complex, PRKRA variant. PRKRA O75569 x1, DICER1 Q9UPY3 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661684. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


prkra = cell.stock(cytosol, "free_prkra", U)
complete = cell.stock(cytosol, "cpx_1072_complete", U)
engaged = cell.stock(cytosol, "cpx_1072_pre_let7", U)
parts: tuple[Component, ...] = (
    Access(pool=prkra).named("cpx_1072_prkra_access"),
    synthesis(prkra, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(prkra, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Contact(left=dicer, right=prkra, joined=complete).named("cpx_1072_complete_contact"),
    endogenous.DicerProcessing(enzyme=complete, precursor=endogenous.precursor,
                               complexed=engaged, duplex=endogenous.duplex, loop=endogenous.loop,
                               association=0.3 / (U * T),
                               cleavage=0.4 / T).named("cpx_1072_processing"),
)
start: dict[Stock, Quantity] = {
    prkra: 1 * U,
    complete: 0 * U,
    engaged: 0 * U,
}

"""R-HSA-9861563. PMID 34383978 observed increased LDH activity
with unchanged LDHA abundance after loss of RanBPM in cultured
cells. Test nondegradative inhibition, without assigning a measured
degree of inhibition or an obligatory GID4 recognition mechanism.
Use an accessible muskelin-CTLH cohort and UBE2H as in l09_mkln1.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_ldha import active
from runs.contributions.l09_gid import charged, idle
from runs.contributions.l09_mkln1 import MuskelinRelease, stages
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LdhaCapture(InhibitorBinding):
    source = (
        "Borrow HMGCS1 client encounter 1/(U T) and release 0.5/T. "
        "Assume a single occupied A4 loses activity in both directions "
        "through capture and tagging. Limit to a pulse before tag "
        "removal or marked tetramer retirement."
    )


held = cell.stock(cytosol, "ctlh_bound_ldha4", U)
marked = cell.stock(cytosol, "ldha4_one_ubiquitin", U)
parts: tuple[Component, ...] = (
    LdhaCapture(inhibitor=stages[0], partner=active, bound=held),
    Access(pool=held).named("ctlh_ldha_access"),
    # One representative modification per tetramer. Return intact
    # muskelin-CTLH and idle E2 after the first 1/(U T) transfer.
    MuskelinRelease(current=held, tagged=marked, enzyme=stages[0],
                    loaded=charged, idle=idle).named("ctlh_ldha_transfer"),
)
# Compare lactate and FLCN occupancy at equal LDHA synthesis. Add
# four chains per held and marked unit, one Ub per marked unit.
start: dict[Stock, Quantity] = {held: 0 * U, marked: 0 * U}

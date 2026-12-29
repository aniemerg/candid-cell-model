"""R-HSA-9861563. PMID 34383978 observed increased LDH activity
with unchanged LDHA abundance after loss of RanBPM in cultured
cells. Test nondegradative inhibition, without assigning a measured
degree of inhibition or an obligatory GID4 recognition mechanism.
Use an accessible muskelin-CTLH cohort and UBE2H as in l09_mkln1.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_ldha import active
from runs.contributions.l09_gid import charged, idle
from runs.contributions.l09_mkln1 import HeldTransfer, MuskelinRelease, stages
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycolyticCapture(InhibitorBinding):
    source = (
        "Borrow HMGCS1 client encounter 1/(U T) and release 0.5/T. "
        "Assume an occupied client loses activity in both directions "
        "through capture and tagging. Limit to a pulse before tag "
        "removal or marked tetramer retirement."
    )


def tag_client(name, client):
    # R-HSA-9861549 and R-HSA-9861692 specify polyubiquitination.
    # Borrow muskelin's illustrative four UBE2H transfers without
    # proteasomal delivery. Each intermediate holds i ubiquitins,
    # one client and the same ligase until final release.
    held = tuple(cell.stock(cytosol, f"ctlh_{name}_ub_{i}", U) for i in range(4))
    marked = cell.stock(cytosol, name + "_ub4", U)
    return (
        GlycolyticCapture(inhibitor=stages[0], partner=client, bound=held[0]).named(name + "_capture"),
        Access(pool=held[0]).named(name + "_held_access"),
        *(HeldTransfer(current=held[i], following=held[i+1], loaded=charged,
                       idle=idle).named(f"{name}_tag_{i+1}") for i in range(3)),
        MuskelinRelease(current=held[-1], tagged=marked, enzyme=stages[0],
                        loaded=charged, idle=idle).named(name + "_tag_4"),
    ), {s: 0 * U for s in (*held, marked)}


# Compare lactate and FLCN occupancy at equal LDHA synthesis.
# Count four A chains per held and released client.
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = tag_client("ctlh_ldha4", active)

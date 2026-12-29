"""Q9ULT8. PMID 22431752 supports Hectd1-dependent K63 modification
and intracellular retention of Hsp90 in mouse cranial mesenchyme.
Conditionally map that activity onto the free human alpha cohort.
Assume the existing K63 editing process applies to both writers.
No secretion rate, endogenous isoform preference or chain length inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_fbxl6 import client, protected
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Hsp90Capture(PerRecognition):
    source = (
        "Assume one free chaperone unit per HECTD1 and 2 T unproductive "
        "residence. Borrow 1/(U T) encounter and donor-transfer scales. "
        "A donor package includes successive E2-to-HECT relays needed "
        "to complete one K63 modification. Only unbound client remains "
        "available to enter HSP90 dimers."
    )


active = cell.stock(cytosol, "active_hectd1", U)
bound = cell.stock(cytosol, "hectd1_hsp90aa1", U)
parts: tuple[Component, ...] = (
    Hsp90Capture(ligase=active, client=client, bound=bound, package=donor, tagged=protected),
    Access(pool=active).named("hectd1_access"),
    Access(pool=bound).named("hectd1_hsp90_access"),
    synthesis(active, 0 * U / T, source="Optional active mesenchymal cohort."),
    degradation(active, 0.1 / T, source="Assume 10 T free lifetime as for FBXL6 ligase."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}

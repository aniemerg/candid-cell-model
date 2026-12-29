"""O95361 row 86998, PMID 22629402. PMID 30143514 Fig 4F links
TRIM16 to K63-linked NRF2 modification in cultured cells. Model one
effective TRIM16-dependent route, with recruitment partners implicit.
No assumption that purified TRIM16 suffices or that all stabilization
is caused by this modification.

The marked factor stays out of KEAP1 capture for the pulse as a limit
of protection. Add protected to the l09_keap1 factor balance. Vary
TRIM16 at matched NFE2L2 and charged donor and follow proteasome use.
No inference of transcription from the size of the protected pool.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_keap1 import factor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NrfProtection(Tagging):
    source = (
        "Borrow l09_fbxl6 effective K63 transfer from a precharged E2 "
        "package, which represents an unspecified chain. One competent "
        "TRIM16 assembly per active unit. No chain editing in this pulse."
    )


active = cell.stock(cytosol, "active_trim16", U)
protected = cell.stock(cytosol, "k63_nfe2l2", U)
route = NrfProtection(ligase=active, client=factor, donor=donor, tagged=protected)
parts: tuple[Component, ...] = (
    route, Access(pool=factor).named("nfe2l2_access"),
    synthesis(active, 0 * U / T, source="Optional preassembled TRIM16 pulse."),
    degradation(active, 0.1 / T, source="Borrow KEAP1 illustrative lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, protected: 0 * U}

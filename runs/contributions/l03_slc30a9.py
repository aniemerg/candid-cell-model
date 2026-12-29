"""Q6PML9 RHEA:72627. PMID 34433664 supports mitochondrial
Zn export in human cells. Model matrix-facing ZnT9 without
assigning all cellular protein to mitochondria. Use two protons
per zinc from curated reaction as a coupling assumption.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_letm1 import LetmExchange
from runs.contributions.l08_zinc import mobile
from runs.contributions.l10_respiration import gradient
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZincProtonExchange(LetmExchange):
    source = (
        "Borrow LETM1 electroneutral 1:2 exchange law and 0.5/T "
        "turnover. Assume 1 U midpoint for exchangeable zinc, "
        "equal effective volumes and rapid IMS exchange. Buffered "
        "proton activity ratio, no direct electrical current. "
        "Reverse flux hypothetical. The proton leg of that law charges "
        "two shared drive equivalents per zinc, spent on export and "
        "formed on import, so zinc export costs the same proton-motive "
        "force as calcium export. Zinc starts empty here."
    )


active = cell.stock(matrix, "inner_membrane_znt9", U)
inside = cell.stock(matrix, "exchangeable_zinc", U)
route = ZincProtonExchange(carrier=active, inside=inside, outside=mobile, drive=gradient)
# Niu et al. PMID 35579278 EV2 Tab3 row 6555 median estimate
# 34900 total copies per primary human hepatocyte. Ploidy, active
# fraction and mitochondrial share unresolved. No copies/U mapping.
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional competent carrier pulse."),
    degradation(active, 0.1 / T, source="Borrow LETM1 lifetime 10 T."),
    # l03_mpp_zinc reloads apo PMPCA:PMPCB from the same matrix zinc.
    Access(pool=inside).named("matrix_exchangeable_zinc_access"),
)
# Compare METAP1 zinc delivery after a matrix input at zero vs unit
# carrier. Each net zinc released charges two H inward to drive.
start: dict[Stock, Quantity] = {active: 0 * U, inside: 0 * U}

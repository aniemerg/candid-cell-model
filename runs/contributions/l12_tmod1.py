"""P28289. PMID 25061212 supports three terminal actin contacts.
PMC4916160 reports neuronal Tmod isoforms and proximity to Tpm3.1/2.
Interpret the existing end opportunities as Tpm-decorated positions
accessible to either isoform in this cohort. Uniform overlap is a
limiting assumption. Compare TMOD2 occupancy and exposed ACTB at
fixed end supply. Count one opportunity and three polymer units
per cap of either kind, with no extra tropomyosin molecules added.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tmod2 import PointedEndCap, opportunities, filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tmod1Cap(PointedEndCap):
    source = (
        "Match TMOD2 association at 1/(U² T) and 4 T residence "
        "to isolate finite-site competition. Allow only release of "
        "intact terminal polymer before disassembly or elongation."
    )


free = cell.stock(cytosol, "tmod1_free", U)
capped = cell.stock(cytosol, "tmod1_capped_triplets", U)
parts: tuple[Component, ...] = (
    Tmod1Cap(exposed=filament, free=free, opportunities=opportunities, capped=capped),
    Access(pool=opportunities).named("tmod_pointed_end_access"),
    Access(pool=free).named("tmod1_access"),
    synthesis(free, 0 * U / T, source="Optional neuronal TMOD1 supply."),
    degradation(free, 0.05 / T, source="Assume free lifetime five cap residences."),
)
start: dict[Stock, Quantity] = {free: 0 * U, capped: 0 * U}

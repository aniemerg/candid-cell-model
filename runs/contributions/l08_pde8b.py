"""O95263 RHEA:25277. Human PDE8B1 apparent cAMP Km 101 ± 12 nM
(PMID 12681444). Use 0.101 U with the PDE4C bulk mapping 1 µM/U.
PMID 21187369 motivates an optional adrenal context from mouse data.
No specific human tissue abundance, microdomain or hormonal output
assigned.

Compare PKA activation at equal small cAMP pulses and matched active
PDE4A or PDE8B1 amounts. At 0.101 U substrate the unallocated PDE8B1
rate is half maximal versus about 5% for PDE4A. One cAMP lost returns
one AMP to shared adenylates. Enzyme is retained during hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions.l08_pde4a import hydrolysis_type, amp, camp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BulkPde8b(hydrolysis_type(0.101 * U)):
    source = (
        "Borrow PDE4A 1/T saturated turnover per active site and assume "
        "uniform access to bulk cAMP, permissive metal loading and "
        "buffered water and protons. No ciliary localization assumed."
    )


active = cell.stock(cytosol, "active_pde8b_sites", U)
route = BulkPde8b(enzyme=active, substrate=camp, product=amp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional pulse of active sites."),
    degradation(active, 0.05 / T, source="Borrow PDE4A 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

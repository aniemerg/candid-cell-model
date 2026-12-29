"""Q9NP56 RHEA:25277. Recombinant human PDE7B in COS-7 cells
(PMID 10814504) gives apparent cAMP Km 0.13 µM, or 0.13 U at the
bulk PDE4C scale of 1 µM/U. Keep the independent 0.2 µM estimate
(PMID 10872825) as a sensitivity alternative.

At fixed cyclase compare PKA activation with 0.1 U optional PDE7B
sites or the same amount of PDE4A alone. At low cAMP their initial
unallocated rates differ by the inverse Km ratio. Each hydrolysis
conserves the combined cAMP and AMP count.
"""

from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions.l08_pde4a import BulkPde4a, amp, camp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BulkPde7b(BulkPde4a):
    source = (
        "Borrow PDE4A 1/T saturated turnover per active site and assume "
        "uniform access to bulk cAMP, permissive metal loading and "
        "buffered water and protons. No ciliary localization assumed."
    )


active = cell.stock(cytosol, "active_pde7b_sites", U)
route = BulkPde7b(enzyme=active, substrate=camp, product=amp, km=0.13 * U)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional pulse of active sites."),
    degradation(active, 0.05 / T, source="Borrow PDE4A 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

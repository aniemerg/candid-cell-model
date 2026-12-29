"""Q8TED0 and Q8IWA0, R-HSA-6790880 and PMID 24219289.
Both proteins contribute to human UTP-A. Assume one UTP15 unit
enters a processome precursor before the WDR75 step for a short
assembly pulse. No isolated binary intermediate or fixed order
across all cohorts is required.

Replace 0.25 U of l06_wdr75.incomplete with the early state. At
matched free WDR75 vary UTP15 and follow 47S capture and A1
processing. Count UTP15 from incomplete through processome reuse.
No extra mature set or change to the Pol I protection rule.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_rps7 import StructuralCapture
from runs.contributions.l06_wdr75 import incomplete
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Utp15Capture(StructuralCapture):
    source = "R-HSA-6790880. Borrow WDR75 4/(U T) capture and stable incorporation."


free = cell.stock(nucleus, "free_utp15", U)
early = cell.stock(nucleus, "ssu_sets_lacking_utp15_wdr75", U)
parts: tuple[Component, ...] = (
    Utp15Capture(free=free, precursor=early, product=incomplete),
    Access(pool=free).named("utp15_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear UTP15 delivery."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime like UTP14A."),
)
start: dict[Stock, Quantity] = {free: 0 * U, early: 0 * U}

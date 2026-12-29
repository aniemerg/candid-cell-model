"""R-HSA-5690790. PMID 26416890 supports mutually exclusive
BAP1-ASXL1 and BAP1-ASXL2 cores. Use an optional preassembled
ASXL2 cohort with partners permissive. Substitute for equal initial
ASXL1 complex in matched-BAP1 comparisons. Follow H2A available
for PRC1 and Ub for UBE2E1 charging. Count bound in both enzyme
and H2A totals and as one Ub until cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2e1 import ubiquitin
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.nuclear_inventory import cell, nucleus, h2a, h2aub
from runs.protein_turnover import synthesis, degradation


class AsxlTwoCapture(Usp21Capture):
    source = (
        "Assume one marked site per functional assembly. Use 0.3/(U T) "
        "capture with 0.5/T escape and 1/T cleavage so the dilute "
        "quasi-steady efficiency matches basal ASXL1 0.2/(U T)."
    )


class AsxlTwoRelease(Usp21Hydrolysis):
    source = (
        "Borrow USP21 1/T cleavage, water buffered. Rapid nuclear "
        "Ub exchange as for UBE2E1. Counterpart enzyme intact."
    )


active = cell.stock(nucleus, "active_bap1_asxl2", U)
held = cell.stock(nucleus, "bap1_asxl2_h2ak119ub", U)
parts: tuple[Component, ...] = (
    AsxlTwoCapture(inhibitor=active, partner=h2aub, bound=held, association=0.3 / (U * T)),
    AsxlTwoRelease(occupied=held, enzyme=active, site=h2a, returned=ubiquitin),
    Access(pool=active).named("bap1_asxl2_access"),
    Access(pool=held).named("bap1_asxl2_h2a_access"),
    synthesis(active, 0 * U / T, source="Optional ASXL2-associated PR-DUB delivery."),
    degradation(active, 0.05 / T, source="Borrow ASXL1-associated 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}

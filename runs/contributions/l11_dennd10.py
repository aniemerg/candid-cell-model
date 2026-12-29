"""Compare VAMP5 cargo delivery and Commander completion under
limiting free DENND10. Count one DENND10 and one nucleotide-free
Rab27B in empty. Include assembled Commander in DENND10 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_commd1 import dennd10
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dennd5a import RabThirtyNineExchange
from runs.contributions.l11_rab27b import inactive, active, gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LateExchange(RabThirtyNineExchange):
    source = (
        "Q8TCE6 PMID 30771381 preferential GDP-RAB27B interaction. "
        "PMID 38459129 endogenous human Commander architecture. Test "
        "exchange by the unassembled endosome-accessible fraction only, "
        "without inferring activity of Commander-bound DENND10. Borrow "
        "DENND5A 1/(U T) GDP release and GTP capture, sharing free GEF "
        "at 2/T with Commander recruitment. Reuse existing Rab27B reset."
    )


empty = cell.stock(cytosol, "dennd10_empty_rab27b", U)
parts: tuple[Component, ...] = (
    LateExchange(gef=dennd10, resting=inactive, empty=empty, active=active, gdp=gdp, gtp=gtp),
    Access(pool=inactive).named("rab27b_gdp_access"),
    synthesis(dennd10, 0 * U / T, source="Optional unassembled DENND10 delivery."),
    degradation(dennd10, 0.1 / T, source="Borrow DENND5A 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {empty: 0 * U}

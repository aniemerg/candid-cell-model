"""Soluble neuronal STMN2 buffers tubulin, protecting itself.

Q93045, PMID 18452648 supports suppression of polymerization.
PMID 15825189 motivates a two-dimer complex. PMID 41171096 reports
preferential tubulin association with soluble STMN2 and stabilization.
Resolve only the soluble fraction with a free-state loss approximation
for turnover through the unobserved membrane route. No independent
catastrophe flux, membrane binding or extra tubulin supply.

Compare STMN1 occupancy and polymer replacement at matched tubulin
with and without STMN2. Include two heterodimers per occupied STMN2.
Sum both STMN2 states plus cumulative loss against input and supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_stmn1 import StathminTrap, soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScgTrap(StathminTrap):
    source = (
        "Borrow STMN1 1/(U² T) effective two-dimer capture and 4 T "
        "residence. Assume full protection until release."
    )


free = cell.stock(cytosol, "soluble_stmn2", U)
bound = cell.stock(cytosol, "stmn2_tubulin_pair", U)
parts: tuple[Component, ...] = (
    ScgTrap(dimer=soluble, free=free, occupied=bound),
    Access(pool=free).named("stmn2_stability_access"),
    synthesis(free, 0 * U / T, source="Optional binding-competent STMN2 pulse."),
    degradation(free, 0.25 / T, source="Assume free lifetime equal to one 4 T binding interval."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

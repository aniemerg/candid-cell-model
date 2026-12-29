"""Q86YJ7. PMID 22298428, rapid UIM-dependent binding in HeLa
cells. Restrict the pulse to unmodified B, since reader ubiquitination
impairs recognition. Exchange with the same tagged surface receptor
as ANKRD13D and epsin. Assume a single reader footprint per receptor.
Track the fraction of K63 packages inaccessible to coated pits without
assigning the ANKRD13A-specific RNF11 ternary observation to B.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_ankrd13d import AnkyrinRecognition, sorted_cargo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


free = cell.stock(cytosol, "surface_ankrd13b", U)
bound = cell.stock(cytosol, "ankrd13b_k63_egfr", U)
parts: tuple[Component, ...] = (
    AnkyrinRecognition(inhibitor=free, partner=sorted_cargo, bound=bound).named("ankrd13b_capture"),
    Access(pool=free).named("surface_ankrd13b_access"),
    synthesis(free, 0 * U / T, source="Optional surface reader pulse as for ANKRD13D."),
    degradation(free, 0.1 / T, source="Borrow ANKRD13D 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

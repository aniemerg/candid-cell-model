"""Q6ZTN6. PMID 22298428 supports rapid Ankrd13 recognition
of ubiquitinated EGFR, K63 preference and reduced uptake with
excess reader in HeLa cells. Model a conditional membrane pool
in which c-Cbl's unresolved EGFR packages display K63 chains.
Leave other substrates and K48 chains outside this assumption.
Test transient exclusion from epsin and CCDC50 capture without
inferring the endogenous net direction of reader action.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spry2 import sorted_cargo
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnkyrinRecognition(InhibitorBinding):
    source = (
        "Use one functional UIM-bearing reader per tagged receptor "
        "with unresolved multivalency. Borrow epsin 1/(U T) capture "
        "and 0.5/T release. Return one intact EGFR with the original "
        "ubiquitin package to surface sorting."
    )


free = cell.stock(cytosol, "surface_ankrd13d", U)
bound = cell.stock(cytosol, "ankrd13d_k63_egfr", U)
parts: tuple[Component, ...] = (
    AnkyrinRecognition(inhibitor=free, partner=sorted_cargo, bound=bound),
    Access(pool=free).named("surface_ankrd13d_access"),
    synthesis(free, 0 * U / T, source="Conditional plasma membrane pulse."),
    degradation(free, 0.1 / T, source="Assume 10 T free residence like c-Cbl."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

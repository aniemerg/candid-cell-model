"""Human respiratory cilia ARMC4 at base and axoneme (Q5T2S8,
PMID 23849778). Assume sequential delivery from the basal pool.
At fixed other partners compare docking_set and motor recruitment
with and without basal supply. Each set, equipped or used register
contains one ODAD2, in addition to free basal and ciliary counts.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_dnaaf19 import odad2
from runs.contributions.l12_odad3 import DockingSubunitEntry
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis

basal = cell.stock(cytosol, "basal_odad2", U)
# Borrow ODAD3 effective 1/T transit. The existing core-dependent
# assembly step accounts for retention at the doublet.
parts: tuple[Component, ...] = (
    DockingSubunitEntry(available=basal, delivered=odad2).named("odad2_entry"),
    synthesis(basal, 0 * U / T, source="Optional mature ARMC4 supply for motile cilia."),
    degradation(basal, 0.05 / T, source="Assume 20 T lifetime as for basal ODAD3."),
)
start: dict[Stock, Quantity] = {basal: 0 * U}

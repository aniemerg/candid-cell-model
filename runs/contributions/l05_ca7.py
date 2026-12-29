"""P43166 RHEA:10748. Human CA VII CO2 hydration apparent Km
11 mM (PMID 15686895) becomes 11 U at CA1's assumed 1 mM/U.
Borrow its turnover ceiling and buffered 10:1 bicarbonate/CO2
equilibrium, replacing the CA1 substrate midpoint. Assume dissolved
gas, buffered protons and water, and active zinc-loaded CA7.

Compare AE3 exchange after a cytosolic gas pulse with matched CA2
and varied neuronal CA7. Include export and fixation in the carbon
balance. Each hydration moves one carbon into shared bicarbonate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ca1 import CarbonExchange, bicarbonate, gas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "active_ca7", U)
parts: tuple[Component, ...] = (
    CarbonExchange(enzyme=active, carbon=gas, base=bicarbonate, km=11 * U).named("ca7_hydration"),
    synthesis(active, 0 * U / T, source="P43166 PMID 15686895. Optional neuronal CA7 input."),
    degradation(active, 0.05 / T, source="Borrow CA1 effective lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

"""P43166 RHEA:10748. Human CA VII CO2 hydration apparent Km
11 mM (PMID 15686895) becomes 11 U at CA1's assumed 1 mM/U.
Borrow its turnover ceiling and buffered 10:1 bicarbonate/CO2
equilibrium, replacing the CA1 substrate midpoint. Assume dissolved
gas, buffered protons and water, and active zinc-loaded CA7.

Compare AE3 exchange after a cytosolic gas pulse with matched CA2
and varied neuronal CA7. Include export and fixation in the carbon
balance. Each hydration moves one carbon into shared bicarbonate.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_ca1 import bicarbonate, gas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation
class CytosolicHydration(Component):
    source = "CA7 PMID 15686895 and CA13 PMID 18618712. Shared CA1 buffered 10:1 ratio, assumed 1 mM per U and 1/T ceiling."
    enzyme: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    km = parameter(11 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme / (km + carbon + 0.1 * base)
    hydrate = flow(source=carbon, target=base, rate=_capacity * carbon, publish_total=True)
    dehydrate = flow(source=base, target=carbon, rate=_capacity * base * 0.1, publish_total=True)




active = cell.stock(cytosol, "active_ca7", U)
# Newly supplied CA7 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ca7
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ca7_location
from runs.nuclear_inventory import cell as ca7_inventory
from runs.contributions.l09_turnover import Access as ca7_access
ca7_unloaded = ca7_inventory.stock(ca7_location, "ca7_unloaded", U)
ca7_retirement = 0.05 / T

# CA7 (UniProt P43166, RHEA:10748) supplies the cytosol pool read by CytosolicHydration.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "CA7", ca7_unloaded, 0 * U / T,
    source='P43166 PMID 15686895. Optional neuronal CA7 input.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    CytosolicHydration(enzyme=active, carbon=gas, base=bicarbonate, km=11 * U).named("ca7_hydration"),
    *expression_birth.parts,
    degradation(ca7_unloaded, ca7_retirement, source="Borrow CA1 effective lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)
start[ca7_unloaded] = 0 * U
parts = (*parts,
    ca7_access(pool=ca7_unloaded).named("bl_ca7_unloaded_access"),
    ca7_access(pool=active).named("bl_ca7_competent_access"),
)

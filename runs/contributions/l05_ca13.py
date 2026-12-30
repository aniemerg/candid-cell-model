"""Q8N1Q1 RHEA:10748. Use the 13.8 mM apparent CO2 hydration
Km (PMID 18618712) at assumed cytosolic 1 mM/U. Match CA7's
buffered pH, water and illustrative 1/T saturated turnover.
At equal gas and other cytosolic isoenzymes, vary CA XIII to
compare bicarbonate available to YRDC. Include fixed carbon and
transporter fluxes in addition to the two soluble carbon pools.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_ca7 import CytosolicHydration, bicarbonate, gas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


active = cell.stock(cytosol, "active_ca13", U)
# Newly supplied CA13 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ca13
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ca13_location
from runs.nuclear_inventory import cell as ca13_inventory
from runs.contributions.l09_turnover import Access as ca13_access
ca13_unloaded = ca13_inventory.stock(ca13_location, "ca13_unloaded", U)
ca13_retirement = 0.05 / T

# CA13 (UniProt Q8N1Q1, RHEA:10748) supplies the cytosol pool read by CytosolicHydration.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "CA13", ca13_unloaded, 0 * U / T,
    source='Optional zinc-loaded CA XIII delivery.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    CytosolicHydration(enzyme=active, carbon=gas, base=bicarbonate, km=13.8 * U).named("ca13_hydration"),
    *expression_birth.parts,
    degradation(ca13_unloaded, ca13_retirement, source="Borrow CA1 effective lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)
start[ca13_unloaded] = 0 * U
parts = (*parts,
    ca13_access(pool=ca13_unloaded).named("bl_ca13_unloaded_access"),
    ca13_access(pool=active).named("bl_ca13_competent_access"),
)

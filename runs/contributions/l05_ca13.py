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
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "active_ca13", U)
parts: tuple[Component, ...] = (
    CytosolicHydration(enzyme=active, carbon=gas, base=bicarbonate, km=13.8 * U).named("ca13_hydration"),
    synthesis(active, 0 * U / T, source="Optional zinc-loaded CA XIII delivery."),
    degradation(active, 0.05 / T, source="Borrow CA1 effective lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

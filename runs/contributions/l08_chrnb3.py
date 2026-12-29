"""Q05901 RHEA:29671. UniProt stoichiometry from PMIDs 11118490
and 16835356 supports two alpha3/beta4 pairs plus beta3. Compare
with CHRNA5 for a fixed, optional supply of preformed pairs.
Assume a shared assembly compartment and matched incorporation
rates. This tests redistribution without assigning an efficacy
difference to accessory chains.

Borrow l08_chrna5 assembly, two-site ACh gating and calcium
tracer plus Na/K currents. In each open and closed state count two
pairs and one accessory. Follow calcium recovery and pump demand
with limiting versus excess pairs. At equal total accessory input
the two branches have identical assumed activity per open receptor.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_chrna5 import NeuronalPentamer, pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.contributions.l11_chrne import CationCurrent, ligand
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


beta3 = cell.stock(cytosol, "available_chrnb3", U)
closed = cell.stock(cytosol, "closed_chrna3_chrnb4_chrnb3", U)
opened = cell.stock(cytosol, "open_chrna3_chrnb4_chrnb3", U)
route = NeuronalPentamer(pair=pair, accessory=beta3, closed=closed, opened=opened,
                         ach=ligand, ca_i=calcium, ca_o=bath).named("chrnb3_gate")
current = CationCurrent(opened=opened, na_i=sodium_in, na_o=sodium_out,
                        k_i=potassium_in, k_o=potassium_out).named("chrnb3_current")
parts: tuple[Component, ...] = (route, current, Access(pool=pair).named("chrna3_chrnb4_access"))
start: dict[Stock, Quantity] = {beta3: 0 * U, closed: 0 * U, opened: 0 * U}

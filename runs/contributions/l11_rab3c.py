"""Compare A/B vesicle residence at equal mobile vesicles with added C.

Q96E17 RHEA:19669, PMID 24891604 GTPase activity. PMID 10364266
reports bovine chromaffin granule membrane enrichment and comparable
10–20 nM Rabphilin3 Kd across the four GTP-loaded isoforms. Borrow
A/B rates to preserve relative affinity, with no conversion between
membrane U and soluble nM. Assume common GEF, GAP and targeting at
low combined occupancy, and a conserved protein pulse. Protection
during binding and productive docking on GAP reset are extrapolated
from A. No isoform-specific net secretion effect is assumed.

Count loaded and held C in vesicle and GTP totals. Include held C in
the Rabphilin balance and both reset routes in Pi production. The
existing mobile and Rabphilin allocations in l11_rab3b also apply here.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cadps2 import docked
from runs.contributions.l11_rab3gap1 import DenseCoreDocking, mobile, gef, gap
from runs.contributions.l11_rab3a import Rab3aResidence, rabphilin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


inactive = cell.stock(cytosol, "rab3c_gdp", U)
loaded = cell.stock(cytosol, "dense_core_rab3c_gtp", U)
held = cell.stock(cytosol, "dense_core_rab3c_gtp_rph3a", U)
route = DenseCoreDocking(
    mobile=mobile, inactive=inactive, donor=gtp, displaced=gdp,
    gef=gef, gap=gap, recruited=loaded, pi=phosphate_c, target=docked,
).named("rab3c_docking")
protection = Rab3aResidence(
    loaded=loaded, rabphilin=rabphilin, held=held,
    free=inactive, vesicle=mobile, pi=phosphate_c,
).named("rab3c_residence")
parts: tuple[Component, ...] = (route, protection)
start: dict[Stock, Quantity] = {inactive: 0 * U, loaded: 0 * U, held: 0 * U}

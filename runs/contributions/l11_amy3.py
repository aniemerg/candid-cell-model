"""Conditional AMY3 assembly competes with AM2 for ER RAMP3.

P30988 R03 GO:0097643. PDB 7TZF resolves human CALCR and RAMP3 with
Gs and rat amylin. Borrow that stoichiometry for an illustrative human
amylin pulse. Reuse AM2 assembly, ligand turnover and Gs exchange rates
to isolate partner availability. Assume one stable pair through COPII
and Golgi passage. Other CALCR fates and ligand cross-reactivity omitted.

Vary CALCR at fixed CALCRL and RAMP3. Compare surface AM2 delivery and
Gs exchange. Count one RAMP3 for each assembled, loaded, outbound, Golgi,
available surface and occupied receptor of both types. Occupied AMY3 also
holds a ligand. Free CALCR plus all AMY3 states closes the CALCR balance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_am2 as am, l11_copii as coat, l12_adrb2 as gs
from runs.contributions.l05_cgrp import ReceptorAccess
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


calcr = cell.stock(cytosol, "er_calcr", U)
amylin = cell.stock(cytosol, "amylin_outside", U)
assembled, loaded, outbound, golgi, site, occupied = (
    cell.stock(cytosol, "amy3_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "surface", "occupied")
)
allocation = ReceptorAccess(precursor=am.ramp3).named("ramp3_access")
response = am.AdrenomedullinResponse(
    receptor=calcr, modifier=am.ramp3, assembled=assembled, site=site, ligand=amylin,
    occupied=occupied, trimer=gs.trimer, active=gs.active, beta_gamma=partner, donor=gtp, released=gdp,
).named("amy3_response")
export = coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("amy3_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=site).named("amy3_delivery")
parts: tuple[Component, ...] = (allocation, response, export, delivery)
start: dict[Stock, Quantity] = {
    x: 0 * U for x in (calcr, amylin, assembled, loaded, outbound, golgi, site, occupied)
}

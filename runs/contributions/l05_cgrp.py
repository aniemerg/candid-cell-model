"""RAMP1 and RAMP3 partition a single CALCRL pulse before COPII export.

Q16602 448635–7, PMID 9620797 (RAMP-dependent ligand selectivity),
PMID 30209400 (human CLR–RAMP1 with CGRP and Gs). Reuse AM2 kinetics
to isolate partner availability, retaining the same closed-cohort
approximation. Each receptor recognizes only its preferred ligand here.
Vary RAMP1 with fixed CALCRL and RAMP3. Track AM2 surface delivery,
CGRP-bound sites and Gs exchange. Sum CALCRL over free precursor and
both routes through occupied surface sites, and free plus bound CGRP.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l03_am2 as am, l11_copii as coat, l12_adrb2 as gs
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorAccess(Component):
    source = "Assume assembly capacity matches the two 1/T hazards at unit RAMP amounts."
    precursor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)


ramp1 = cell.stock(cytosol, "er_ramp1", U)
cgrp = cell.stock(cytosol, "cgrp_outside", U)
assembled, loaded, outbound, golgi, site, occupied = (
    cell.stock(cytosol, "cgrp_receptor_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "surface", "occupied")
)
allocation = ReceptorAccess(precursor=am.calcrl)
response = am.AdrenomedullinResponse(
    receptor=am.calcrl, modifier=ramp1, assembled=assembled, site=site, ligand=cgrp,
    occupied=occupied, trimer=gs.trimer, active=gs.active, beta_gamma=partner, donor=gtp, released=gdp,
).named("cgrp_response")
export = coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("cgrp_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=site).named("cgrp_delivery")
parts: tuple[Component, ...] = (allocation, response, export, delivery)
start: dict[Stock, Quantity] = {
    x: 0 * U for x in (ramp1, cgrp, assembled, loaded, outbound, golgi, site, occupied)
}

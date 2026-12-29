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
    source = (
        "Assume assembly capacity matches the 1/T hazards at unit RAMP "
        "amounts. The default covers two of them, as for the shared "
        "adrenomedullin ligand in l05_am1."
    )
    precursor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)


ramp1 = cell.stock(cytosol, "er_ramp1", U)
cgrp = cell.stock(cytosol, "cgrp_outside", U)
assembled, loaded, outbound, golgi, site, occupied = (
    cell.stock(cytosol, "cgrp_receptor_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "surface", "occupied")
)
# Three RAMPs now draw on the one CALCRL pulse: RAMP1 here, RAMP2 in
# l05_am1 and RAMP3 in l03_am2. Raise the ceiling to three unit demands,
# from the two this file was written with, so adding a RAMP does not
# throttle the others.
allocation = ReceptorAccess(precursor=am.calcrl, ceiling=3 / T).named("calcrl_assembly_access")
response = am.AdrenomedullinResponse(
    receptor=am.calcrl, modifier=ramp1, assembled=assembled, site=site, ligand=cgrp,
    occupied=occupied, trimer=gs.trimer, active=gs.active, beta_gamma=partner, donor=gtp, released=gdp,
).named("cgrp_response")
export = coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("cgrp_export")
# PMID 9620797 and PMID 10347248: the RAMP1 receptor reaches the surface
# terminally glycosylated, unlike the adrenomedullin receptors. The
# direct dispatch is switched off so the Golgi maturation route of
# l05_calcrl_glycan owns this delivery, as l05_am1 switched off the
# lumped AM2 exchange. Set it back to 0.5/T to bypass maturation.
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=site, dispatch=0 / T).named("cgrp_delivery")
parts: tuple[Component, ...] = (
    allocation, response, export, delivery,
    # Owner policy for the Golgi stage, drawn by that maturation step.
    ReceptorAccess(precursor=golgi).named("cgrp_receptor_golgi_access"),
)
start: dict[Stock, Quantity] = {
    x: 0 * U for x in (ramp1, cgrp, assembled, loaded, outbound, golgi, site, occupied)
}

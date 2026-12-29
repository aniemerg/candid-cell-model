"""O60895 PMID 32296767 cryo-EM AM1 with adrenomedullin and Gs.
One RAMP2 and one CALCRL stay paired from ER through surface occupancy.
Borrow AM2 assembly and signaling parameters as a matched comparison.
Compare CGRP receptor delivery and AM2 capture of PAM-derived ligand
at fixed CALCRL and RAMP3. Account for agonist held by both receptors
during nucleotide exchange. No preferential affinity inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_am2 as am, l11_copii as coat, l12_adrb2 as gs
from runs.contributions.l05_cgrp import ReceptorAccess
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


ramp2 = cell.stock(cytosol, "er_ramp2", U)
assembled, loaded, outbound, golgi, site, occupied = states = tuple(
    cell.stock(cytosol, "am1_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "surface", "occupied")
)
parts: tuple[Component, ...] = (
    am.AdrenomedullinResponse(
        receptor=am.calcrl, modifier=ramp2, assembled=assembled, site=site, ligand=am.ligand,
        occupied=occupied, trimer=gs.trimer, active=gs.active, beta_gamma=partner,
        donor=gtp, released=gdp,
    ).named("am1_response"),
    coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("am1_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=site).named("am1_delivery"),
    ReceptorAccess(precursor=am.ligand).named("adrenomedullin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, ramp2)}

"""O60894 PMID 35324283, IUPHAR AMY1 receptor entry 44.
One RAMP1 plus CALCR diverts the two precursors from CALCRL and
RAMP3 respectively. Preserve the pair through ER exit and delivery.
Only resolve amylin binding here, ignoring cross-reactivity with CGRP.
Borrow AMY3 kinetics for the human ligand and Gs. Compare AMY3 and
CGRP receptor surface cohorts over a fixed precursor pulse. One
amylin remains on each occupied AMY1 or AMY3 during Gs exchange.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_am2 as am, l11_copii as coat, l12_adrb2 as gs
from runs.contributions.l05_cgrp import ReceptorAccess, ramp1
from runs.contributions.l11_amy3 import calcr, amylin
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


assembled, loaded, outbound, golgi, site, occupied = states = tuple(
    cell.stock(cytosol, "amy1_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "surface", "occupied")
)
parts: tuple[Component, ...] = (
    am.AdrenomedullinResponse(
        receptor=calcr, modifier=ramp1, assembled=assembled, site=site, ligand=amylin,
        occupied=occupied, trimer=gs.trimer, active=gs.active, beta_gamma=partner,
        donor=gtp, released=gdp,
    ).named("amy1_response"),
    coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("amy1_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=site).named("amy1_delivery"),
    *(ReceptorAccess(precursor=s).named(name) for s, name in (
        (calcr, "calcr_access"), (ramp1, "ramp1_access"), (amylin, "amylin_access"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""O60895 PMID 32296767 cryo-EM AM1 with adrenomedullin and Gs.
One RAMP2 and one CALCRL stay paired from ER through surface occupancy.
Borrow AM2 assembly and signaling parameters as a matched comparison.
Compare CGRP receptor delivery and AM2 capture of PAM-derived ligand
at fixed CALCRL and RAMP3. Account for agonist held by both receptors
during nucleotide exchange. No preferential affinity inferred.

R-HSA-9861300 and R-HSA-9861324 are resolved here for AM1. The
ligand-occupied receptor takes one Gs heterotrimer and one free GDP
leaves. That nucleotide-free complex is the state of the PMID
32296767 structure. It holds ligand, receptor, alpha-s and
beta-gamma and no guanine until one free GTP arrives, which frees
alpha-s-GTP, beta-gamma and the still-occupied receptor. Heterotrimer
falls and alpha-s-GTP rises. The recycled beta-gamma is the shared
l11_gnao1 pool, and alpha-s-GTP is read and reset by the l12_adrb2
routes. The lumped AM1 exchange is switched off below so one route
owns the event. AM2 keeps its lumped exchange. With little GTP, AM1
now withholds Gs from the other Gs-coupled receptors. Implemented
without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l03_am2 as am, l11_copii as coat, l12_adrb2 as gs
from runs.contributions.l05_cgrp import ReceptorAccess
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_gpr52 import SelfActivation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


ramp2 = cell.stock(cytosol, "er_ramp2", U)
assembled, loaded, outbound, golgi, site, occupied = states = tuple(
    cell.stock(cytosol, "am1_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "surface", "occupied")
)
class AmOneCoupling(SelfActivation):
    source = (
        "PMID 32296767 nucleotide-free AM1, adrenomedullin and Gs "
        "complex. Borrow the l12_gpr52 split of one reference "
        "exchange into two equal waits, 2/(U T) coupling with GDP "
        "release and 2/(U T) GTP loading, which matches the lumped "
        "1 T AM2 scale at unit partners. Assumed: the ligand cannot "
        "leave while Gs is held, and GDP does not rebind. The class "
        "publishes the one policy for the occupied receptor, shared "
        "by ligand release and coupling."
    )


empty = cell.stock(cytosol, "am1_adm_nucleotide_free_gs", U)
parts: tuple[Component, ...] = (
    am.AdrenomedullinResponse(
        receptor=am.calcrl, modifier=ramp2, assembled=assembled, site=site, ligand=am.ligand,
        occupied=occupied, trimer=gs.trimer, active=gs.active, beta_gamma=partner,
        donor=gtp, released=gdp, activation=0 / (U * U * T),
    ).named("am1_response"),
    AmOneCoupling(receptor=occupied, gs=gs.trimer, bound=empty, alpha=gs.active,
                  pair=partner, donor=gtp, released=gdp).named("l08b_am1_gs_coupling"),
    coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("am1_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=site).named("am1_delivery"),
    ReceptorAccess(precursor=am.ligand).named("adrenomedullin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, ramp2, empty)}

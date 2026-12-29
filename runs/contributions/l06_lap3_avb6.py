"""Vary ER pro-TGF-beta3 at fixed LTBP1, beta1 precursor and COPII.
Compare shared fibronectin engagement and LAP1 capture. Count one
LTBP1 and one ligand dimer throughout transport and surface binding.
Keep mature TGF-beta3 binding to proteoglycans separate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_lap_avb6 import LatencyContact, exposed
from runs.contributions.l06_ltbp1_lap import LatentAssembly, binding, furin
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatentThreeAssembly(LatentAssembly):
    source = (
        "PMID 10930463 LTBP1 binding across isoforms. Borrow TGFB1 "
        "1 T unit association and paired processing by FURIN, one "
        "COPII slot and 2 T delivery with LAP3 still associated."
    )


class LapThreeContact(LatencyContact):
    source = (
        "R-HSA-2396029 PMID 12358597 alphaVbeta6 recognition of LAP3. "
        "Assume local accessibility upon secretion, one integrin per "
        "complex and the same 1/(U T) capture and 2 T residence as "
        "LAP1. Omit matrix traction and activation."
    )


precursor, cargo, loaded, outbound, golgi, processed, latent, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_protgfb3_dimer", "er_ltbp1_protgfb3", "copii_ltbp1_protgfb3", "outbound_ltbp1_protgfb3",
        "golgi_ltbp1_protgfb3", "golgi_ltbp1_lap_tgfb3", "external_ltbp1_lap_tgfb3", "avb6_ltbp1_lap_tgfb3",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=binding).named("er_free_ltbp1_access"),
    LatentThreeAssembly(binding=binding, precursor=precursor, cargo=cargo, golgi=golgi,
                        enzyme=furin, processed=processed),
    Budding(cargo=cargo, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("lap3_export"),
    SurfaceDelivery(arrived=processed, exposed=latent).named("lap3_secretion"),
    LapThreeContact(receptor=exposed, sites=latent, occupied=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""P51572 PMID 9396746. BHK cell data support BAP31-assisted
cellubrevin export. Select human ER-inserted VAMP3 with one
available BAP31 site per chain. Assume capture followed by local
release to an export-ready pool. No BAP31 travel required. Follow
a fraction sorted to late endosomal carriers after Golgi transit.

Replace part of the l11_rhobtb3 VAMP3 preload with ER input.
Compare GCC185-dependent return and NSF demand as BAP31 varies.
One VAMP3 per stage through pairing, one BAP31 site only during
capture and one coat slot only during loading.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_rhobtb3 import vamp3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CellubrevinHandoff(Component):
    source = "Assume 1 T local release competing with 2 T abort after unit encounter."
    complexed: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    finish = cycle(rate=release * complexed, per_cycle=[move(1, complexed, ready), form(1, chaperone)],
                   publish_extent=True)


class EndosomeArrival(SurfaceDelivery):
    source = "Assume 2 T post-Golgi sorting into the available late-carrier VAMP3 cohort."


site, inserted, held, ready, loaded, outbound, golgi = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_bcap31_sites", "er_inserted_vamp3", "er_bcap31_vamp3", "er_ready_vamp3",
    "copii_vamp3", "outbound_vamp3", "golgi_vamp3",
))
parts: tuple[Component, ...] = (
    SkaPairing(first=site, second=inserted, pair=held).named("bcap31_cellubrevin"),
    CellubrevinHandoff(complexed=held, chaperone=site, ready=ready),
    Access(pool=site).named("bcap31_site_access"),
    Access(pool=held).named("bcap31_vamp3_access"),
    Budding(cargo=ready, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("vamp3_exit"),
    EndosomeArrival(arrived=golgi, exposed=vamp3),
    synthesis(site, 0 * U/T, source="Optional ER BAP31 site input."),
    degradation(site, 0.05/T, source="Assume 20 T free lifetime without mapping hepatocyte hours to T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

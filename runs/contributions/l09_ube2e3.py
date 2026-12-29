"""Q969T4. PMID 15545318 links importin-11 engagement to the
charged class III E2 thioester. Transfer UbcM2 behavior to human
UBE2E3 and borrow the UBE2E2 capture and release coefficients
(1/(U T) each). Count bound cargo toward the shared IPO11 total
and retain one ubiquitin on each charged, bound or nuclear E2.
Leave NEDD4L channel retrieval to l11_sgk3.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_ipo11 import DirectImport, receptor, returning, ran_gtp
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


idle, charged, bound = (
    cell.stock(cytosol, name, U) for name in ("ube2e3", "ube2e3_ub", "ipo11_ube2e3_ub")
)
delivered = cell.stock(nucleus, "ube2e3_ub", U)
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2e3"),
    DirectImport(receptor=receptor, cargo=charged, bound=bound, ran=ran_gtp,
                 delivered=delivered, returning=returning).named("ipo11_ube2e3_import"),
    Access(pool=receptor).named("ipo11_access"),
    Access(pool=idle).named("ube2e3_access"),
    synthesis(idle, 0 * U / T, source="Optional cytosolic pulse as for UBE2E2."),
    degradation(idle, 0.1 / T, source="Borrow UBE2E2 10 T idle lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, charged, bound, delivered)}

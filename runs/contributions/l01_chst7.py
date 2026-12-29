"""R03 Q9NS84 row 711720 IDA PMID 10781596 and NCBI Gene 56548.

Supply unmodified GalNAc sites on Golgi chondroitin and follow existing
TPST2 and GAL3ST1 outputs at fixed PAPS. Count sites, not chains. Each
new 6-O-sulfate accounts for one PAPS converted to PAP. Keep these sites
separate from terminal fragments after lysosomal delivery in l09_galns.

Borrow l02_gal3st1.Sulfation and its illustrative 1/(U² T) rate for
low-load transfer in the same compartment. No inference of equal measured
affinities. Leave GlcNAc acceptors outside this chondroitin comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l02_gal3st1 import Sulfation, paps, pap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


active = cell.stock(cytosol, "golgi_active_chst7", U)
sites = cell.stock(cytosol, "golgi_chondroitin_galnac6oh", U)
sulfated = cell.stock(cytosol, "golgi_chondroitin_galnac6s", U)
transfer = Sulfation(active=active, donor=paps, spent=pap, acceptor=sites, product=sulfated).named("chst7")
supply = synthesis(active, 0.05 * U / T, source="Assume Golgi delivery balancing unit enzyme stock.")
loss = degradation(active, 0.05 / T, source="Assume effective 20 T lifetime.")
# The transfer here, the CHST3 transfer in l05b_chst3 and the
# glucuronate elongation of l05_chondroitin_glca all spend the
# unmodified GalNAc sites, so that pool needs one policy, kept with its
# declaration; its ceiling now covers three unit demands rather than
# the default two, since sulfation and further elongation compete.
parts: tuple[Component, ...] = (
    transfer, supply, loss,
    Access(pool=sites, ceiling=3 / T).named("chondroitin_galnac6oh_access"),
)
start: dict[Stock, Quantity] = {active: 1 * U, sites: 0 * U, sulfated: 0 * U}

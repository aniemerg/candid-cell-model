"""doi:10.1038/ncomms7428. Human HEK293 association studies recover
SAP49 and SAP145 with PRMT9. Resolve one of each on the previously
paired input. The assumed pairing order applies to this delivery
route only. No intrinsic SAP49 requirement for isolated methyl transfer.

Vary free SAP49 at matched unpaired SAP145 and PRMT9 for methyl donor
use and DDX42 recruitment. One of each travels through all SAP145
methyl states, SMN, delivered and SF3b pools. Limit exchange to
unmodified pairs during the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_prmt9 import plain
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SapPair(CapPartner):
    source = "Assume 1 T unit capture competing with a 2 T mean release as for LSM2/3."


sap49 = cell.stock(cytosol, "free_sf3b4", U)
sap145 = cell.stock(cytosol, "free_sf3b2", U)
parts: tuple[Component, ...] = (
    Access(pool=plain).named("sap145_sap49_access"),
    SapPair(cap=sap145, partner=sap49, occupied=plain, association=1 / (U * T)),
)
start: dict[Stock, Quantity] = {sap49: 0 * U, sap145: 0 * U}

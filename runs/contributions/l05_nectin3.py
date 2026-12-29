"""R-HSA-420584. PMID 15741237 explicitly reports the Necl-1
to nectin-3 contact, distinct from the nectin-1 partner in PMID
11544254. Assume the same 1 T unit encounter and 2 T residence.
Keep the CADM3 complex outside the nectin-1 afadin pool to preserve
partner identity on release. Limit to early competition before
afadin association with this alternate contact. At matched CADM1
vary free nectin-3 and compare FARP1 recruitment and actin tethering.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nectin3 import NectinContact, surface
from runs.contributions.l05_cadm3 import opposing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternateNectinContact(NectinContact):
    source = __doc__


pair = cell.stock(cytosol, "nectin3_opposed_cadm3", U)
parts: tuple[Component, ...] = (
    AlternateNectinContact(surface=surface, opposed=opposing, pair=pair),
    Access(pool=surface).named("nectin3_surface_access"),
    Access(pool=opposing).named("opposing_cadm3_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}

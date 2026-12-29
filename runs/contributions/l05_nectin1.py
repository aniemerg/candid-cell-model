"""R-HSA-420582. PMID 15741237 identifies calcium-independent
Necl-1 adhesion to nectin-1. Use the orientation shared with the
nectin-1 to nectin-3 junction of PMID 11544254. Cell-side CADM3
is distinct from opposing CADM3, and one external nectin-1 cannot
bind both CADM3 and nectin-3 at once. Compare afadin recruitment
with fixed opposed nectin-1. Borrow the same 1 T unit association
and 2 T residence. Assign no direct afadin capture by CADM3.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nectin3 import NectinContact, opposed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadmNectinOne(NectinContact):
    source = __doc__


surface = cell.stock(cytosol, "unpaired_surface_cadm3", U)
pair = cell.stock(cytosol, "cadm3_opposed_nectin1", U)
parts: tuple[Component, ...] = (
    CadmNectinOne(surface=surface, opposed=opposed, pair=pair),
    Access(pool=opposed).named("opposed_nectin1_access"),
)
start: dict[Stock, Quantity] = {surface: 0 * U, pair: 0 * U}

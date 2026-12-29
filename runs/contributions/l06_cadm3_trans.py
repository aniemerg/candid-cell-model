"""CADM3 on each side can enter a homotypic contact instead of
the existing heterotypic junctions. Track one chain per side per
pair. Follow the remaining opposed CADM3 available to CADM1 and
nectin-3 and surface CADM3 available to opposed nectin-1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nectin3 import NectinContact
from runs.contributions.l05_nectin1 import surface
from runs.contributions.l05_cadm3 import opposing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeclOneTrans(NectinContact):
    source = (
        "R-HSA-420592, PMIDs 16467305 and 17967169. Select CADM3 "
        "homotypic trans adhesion. Borrow l05_nectin1 unit encounter "
        "1/(U T) and 2 T mean residence, no lateral clustering or "
        "direct afadin binding. Maintain finite boundary sites."
    )


contact = cell.stock(cytosol, "cadm3_trans_homodimer", U)
parts: tuple[Component, ...] = (
    Access(pool=surface).named("unpaired_surface_cadm3_access"),
    NeclOneTrans(surface=surface, opposed=opposing, pair=contact),
)
start: dict[Stock, Quantity] = {contact: 0 * U}

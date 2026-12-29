"""CPX-462 (ECO:0005546), R-HSA-1226052. One FRAT2 per GSK3B.
PMID 22064483 documents Frat-mediated transport in pluripotent cells.
Extrapolate FRAT1 kinetics to FRAT2 by analogy, without inferring
equal measured affinities. Use only in a FRAT2-positive pulse.

Compare FRAT1 export with the same starting kinase and added FRAT2.
Both pathways feed the same cytosolic FBXO17 client. Count adapter
in free, bound, exported and returning forms, and one kinase in each
of the two complexes before release.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_frat1 import FratExport, kinase
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


adapter = cell.stock(nucleus, "frat2", U)
bound = cell.stock(nucleus, "frat2_gsk3b", U)
exported = cell.stock(cytosol, "frat2_gsk3b", U)
mobile = cell.stock(cytosol, "frat2", U)
route = FratExport(adapter=adapter, kinase=kinase, bound=bound, exported=exported,
                   mobile=mobile, released=client).named("frat2_export")
parts: tuple[Component, ...] = (route, Access(pool=kinase).named("nuclear_gsk3b_access"))
start: dict[Stock, Quantity] = {adapter: 0 * U, bound: 0 * U, exported: 0 * U, mobile: 0 * U}

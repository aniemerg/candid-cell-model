"""Developing neuron with MAP2c instead of a MAP4 pulse. Compare
l12_kif5c delivery at fixed GRIP cargo and varying MARK1. Include the
bound MAP2c footprint in the dimer total. Track MAP2c as free, bound
or released with a retained phosphate. No extra polymer input.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_map4 import MapFourProtection
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_mark1 import kinase, bare
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MapTwoProtection(MapFourProtection):
    source = (
        "PMID 8631898 in vitro MARK-dependent release and PMID 10542369 "
        "MAP2c phosphorylation in CHO cells. Use MARK1 as family proxy. "
        "Assume the same one-dimer exclusion, 2 T residence and unit "
        "transfer as MAP4. A protected segment cannot serve as the "
        "available polymer in the dendritic kinesin route. This assumes "
        "local crowding, without specifying a motor binding site."
    )


free = cell.stock(cytosol, "available_map2c", U)
protected = cell.stock(cytosol, "map2c_protected_dimer", U)
modified = cell.stock(cytosol, "mark_phosphorylated_map2c", U)
# PMID 3463956 maps overlapping tau and MAP2 contacts on mammalian
# beta tubulin. PMC5518172 describes MAP2c during axon formation.
# Only supply nascent axonal tracks alongside MAP2c before mature
# polarization. Count reserved sites separately from bulk polymer.
# Compare tau capture and MAP7D2 access at fixed total MAP2c.
bound = cell.stock(cytosol, "map2c_nascent_track", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("map2c_access"),
    Access(pool=protected).named("protected_map2c_access"),
    Access(pool=bound).named("nascent_map2c_access"),
    MapTwoProtection(enzyme=kinase, free=free, exposed=polymer, protected=protected,
                     modified=modified, atp=atp_c, adp=adp_c),
    MapTwoProtection(enzyme=kinase, free=free, exposed=bare, protected=bound,
                     modified=modified, atp=atp_c, adp=adp_c).named("nascent_track_map2c"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, protected, modified, bound)}

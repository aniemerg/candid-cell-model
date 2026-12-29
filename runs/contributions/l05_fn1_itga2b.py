"""R-HSA-349593 PMID 16933105. Restrict to intact fibronectin
sites presenting the synergy region with the primary contact.
Treat the two regions as one footprint per engaged alphaIIb beta3,
unavailable to THBS1 during occupancy. Assume the same 1 T unit
association and 2 T residence as other FN contacts without mapping
shear to T. Count one talin per contact. Compare THBS1 occupancy
as TGM2 supplies vacant matrix sites."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_itga2b import engaged
from runs.contributions.l12_avb6 import vacant
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlateletFibronectin(MatrixContact):
    source = __doc__


held = cell.stock(cytosol, "fn1_itga2b_itgb3_talin", U)
parts: tuple[Component, ...] = (
    PlateletFibronectin(receptor=engaged, matrix=vacant, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}

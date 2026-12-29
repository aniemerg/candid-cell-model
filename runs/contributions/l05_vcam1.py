"""R-HSA-265428 PMID 10209034 reports human endothelial VCAM1
contacts. Assume one accessible patch on the opposing membrane
per talin-associated receptor and mutual exclusion with tenascin-C.
Borrow its 1 T unit encounter and 2 T residence. Compare free
tenascin sites and return of talin at fixed alpha9 export.
The opposing face is a boundary input without independent dynamics.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_itga9 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaNineVcam(MatrixContact):
    source = __doc__


opposed = cell.stock(cytosol, "opposed_vcam1", U)
held = cell.stock(cytosol, "vcam1_itga9_itgb1_talin", U)
parts: tuple[Component, ...] = (
    AlphaNineVcam(receptor=attached, matrix=opposed, bound=held),
)
start: dict[Stock, Quantity] = {opposed: 0 * U, held: 0 * U}

"""R-HSA-420595. PMID 12826663 directly supports Necl-2 to
nectin-3 heterophilic adhesion in an epithelial comparison. The
event packet's PMID 12759359 concerns CD155. Supply apposed CADM1
independently of cell-side CADM1 tails. Count one unit of each
contact partner until release. As for apposed CADM3 assume 1 T
unit encounter, 2 T residence and no afadin recruitment during this
early contact. Compare nectin-1 retention and free CADM3 under
the shared surface nectin-3 limit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nectin3 import NectinContact, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadmOneNectinThree(NectinContact):
    source = __doc__


opposed = cell.stock(cytosol, "opposed_cadm1", U)
pair = cell.stock(cytosol, "nectin3_opposed_cadm1", U)
parts: tuple[Component, ...] = (
    CadmOneNectinThree(surface=surface, opposed=opposed, pair=pair),
)
start: dict[Stock, Quantity] = {opposed: 0 * U, pair: 0 * U}

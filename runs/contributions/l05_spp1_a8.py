"""R-HSA-216061 PMID 9614184 supports osteopontin recognition
in purified protein and K562 adhesion assays. Assume accessible
intact SPP1, one talin-engaged alpha8 beta1 per site and exclusion
of proteases during contact. Borrow nephronectin 1 T encounter
at unit input and 2 T residence. Compare N-terminal fragment
production with matched active proteases as alpha8 export varies."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l11_itga8 import attached
from runs.contributions.l09_spp1 import intact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaEightSpp(MatrixContact):
    source = __doc__


held = cell.stock(cytosol, "spp1_itga8_itgb1_talin", U)
parts: tuple[Component, ...] = (
    AlphaEightSpp(receptor=attached, matrix=intact, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}

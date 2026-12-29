"""R-HSA-2396370. PMID 2430969 tested native collagen II, III and V
with human plasma vitronectin in vitro. Select accessible type II,
N-processed type III and BMP1-processed type V, excluding denatured
fragments. Use the common mobile pool and contact yield of one per
retained trimer. Each recruitment removes that trimer from the free
protease substrate pool and exposes a PAI-1 or alphaVbeta3 site.

Compare V processing by MMP2 at fixed vitronectin while adding II.
Count the retained states in their respective collagen balances.
The mobile-to-contact transfer accounts for vitronectin separately.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l02_col5a1 import cut
from runs.contributions.l02_vtn import vtn
from runs.contributions.l02_vtn_collagen import VitronectinDeposition, mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibrillarDeposition(VitronectinDeposition):
    source = "PMID 2430969. Assume equal 1/(U T) capture and stable deposition as for types I, IV, VI."


ii, iii, v = states = tuple(
    cell.stock(cytosol, "extracellular_vtn_retained_" + label, U) for label in ("ii", "iii", "v")
)
route = FibrillarDeposition(mobile=mobile, sites=vtn, first=fibril, second=third, third=cut,
                            held_first=ii, held_second=iii, held_third=v)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""RING2, PCGF5-AUTS2, RYBP and CKIIA1 compete with other PRC1 cohorts.

CPX-7589 Description (ECO:0005547) assigns the CK2-associated variant
suppressed ligase activity. Gao et al. doi:10.1038/nature13921, Fig 3,
support inhibition in reconstituted RING1B-PCGF5-AUTS2 and a separate
p300 recruitment function. Treat inhibition as complete after assembly.
Thus competition for H2A writing is indirect via free RNF2 and RYBP.
No direct H2A occupancy assigned without binding or residence evidence.

Borrow the existing PCGF5 capture and activating variant rates in U,T.
Assume one partner set each despite unresolved (0) counts. The free
CKIIA1 sets named for PRC1.3 are available to both before commitment.
Count core, assembled and bound in the RNF2 and PCGF5 inventories.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_ck2a1 import ck2a1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pcgf5 import CoreCapture, pcgf5
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_yaf2 import activating_variant
from runs.nuclear_inventory import cell, nucleus


core = cell.stock(nucleus, "ring2_pcgf5_auts2", U)
assembled = cell.stock(nucleus, "prc15_ring2_rybp_ck2a1", U)
bound = cell.stock(nucleus, "prc15_ring2_rybp_ck2a1_p300", U)
capture = CoreCapture(ring=ring2, partners=pcgf5, scaffold=core).named("ring2_pcgf5_capture")
parts: tuple[Component, ...] = (
    capture, RemodelerAccess(pool=core).named("ring2_pcgf5_access"),
    *activating_variant("7589", core, rybp, ck2a1, assembled, bound),
)
start: dict[Stock, Quantity] = {core: 0 * U, assembled: 0 * U, bound: 0 * U}

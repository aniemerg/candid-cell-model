"""CPX-7582 shares the RING1 scaffold with 7585 and RYBP with 7588.

CPX-7582 Description supports coactivation with absent ligase activity.
The CK2 explanation is tentative. PMID 25519132 supports p300 recruitment
and CK2 inhibition for RING1B in PRC1-AUTS2. Transfer the net effect to
this RING1A complex without assigning a particular phosphorylation site.
Use one preassembled set per unresolved (0) roster element as in 7585.
Match its assembly, capture and acetylation coefficients in U and T.
Assume stable commitment on this interval. No second partner supply.

Supply RING1-PCGF5-AUTS2 core, mixed CK2 and RYBP with YAF2 present.
Track redistribution of both vacant and p300-bound sets from 7585.
Any change in H2AK119ub comes indirectly through competition or H3 state.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_pcgf5 import core
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_yaf2 import activating_variant, mixed_ck2
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "prc15_ring1_rybp_mixed_ck2", U)
bound = cell.stock(nucleus, "prc15_ring1_rybp_mixed_ck2_p300", U)
parts: tuple[Component, ...] = activating_variant("7582", core, rybp, mixed_ck2, assembled, bound)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

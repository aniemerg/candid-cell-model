"""CPX-7586 Description (inferred) supports EP300 recruitment.

Gao et al. PMID 25519132 identified CK2 suppression of ligase activity
in related RING1B complexes. Extrapolate to this CKIIA1-RING1A variant
without assigning direct H2A writing. Assume a stable assembled state
with rapid phosphorylation implicit. Capture a functional set per
partner on the same 1 T scale as CPX-7585, leaving (0) counts open.
At fixed YAF2 and PCGF5-AUTS2, adding CKIIA1 permits competition with
the mixed CK2 route and can withhold RING1A from PCGF6 ligases.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_ck2a1 import ck2a1
from runs.contributions.l07_pcgf5 import core
from runs.contributions.l07_yaf2 import activating_variant, yaf2
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "prc7586_available", U)
bound = cell.stock(nucleus, "prc7586_p300", U)
parts: tuple[Component, ...] = activating_variant("7586", core, yaf2, ck2a1, assembled, bound)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

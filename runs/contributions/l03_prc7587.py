"""CPX-7587 Description (inferred) contradicts direct H2A writing.

Gao et al., PMID 25519132, CK2 kinase assays and P300 recruitment
support suppression of RING1B ligase activity and an activating route.
Assume captured CKIIA2 represents the inhibited state. Leave the
phosphorylation step implicit. H2A output can change through RNF2
and RYBP withdrawal from active ligases. Compare matched PCGF5-AUTS2,
RYBP and CKIIA2 pulses with and without assembly at fixed free RNF2.
Borrow CPX-7589 core access and 1 T assembly at unit partner amounts.
One functional equivalent per partner leaves (0) counts unresolved.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_prc7589 import core
from runs.contributions.l07_ck2a2 import ck2a2
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_yaf2 import activating_variant
from runs.nuclear_inventory import cell, nucleus


assembled = cell.stock(nucleus, "prc7587_available", U)
bound = cell.stock(nucleus, "prc7587_p300", U)
parts: tuple[Component, ...] = activating_variant("7587", core, rybp, ck2a2, assembled, bound)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

"""Allow mixed CK2 to retain a RING1A–PCGF5 scaffold through YAF2.

CPX-7585 Description and CPX-2437 roster entry support this conditional
activating assembly. Borrow the suppressed ligase and p300 model from
l07_pcgf5 (Gao et al. doi:10.1038/nature13921, related RING1B complex).
Neither YAF2 substitution nor the mixed kinase composition establishes a
new catalytic rate. Use the same timescales and unresolved set accounting.

Add 0.5 U mixed CK2 to the shared YAF2 and PCGF5 pulse. CPX-2289 can
draw on both of those free adaptor and kinase pools, while CPX-7581
competes for the same RING1A scaffold through a different adaptor.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_pcgf5 import core
from runs.contributions.l07_yaf2 import activating_variant, mixed_ck2, yaf2
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "prc15_ring1_yaf2_mixed", U)
bound = cell.stock(nucleus, "prc15_ring1_yaf2_mixed_p300", U)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = activating_variant("7585", core, yaf2, mixed_ck2, assembled, bound)

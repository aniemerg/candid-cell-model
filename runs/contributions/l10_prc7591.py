"""CPX-7591 competes for RNF2 without writing H2AK119ub directly.

CPX-7591 Description and Q86SE9 roster (ECO:0005547, inferred) specify
PCGF5 rather than the PCGF3 cohort in CPX-2297. Gao et al. PMID 25519132
found CK2 inhibition of the ligase and p300-dependent activation in
PRC1-AUTS2 studies. Borrow this direction for the mixed CK2 YAF2 variant.
Assume rapid inhibitory phosphorylation, buffering kinase substrates.
Do not infer copy numbers from (0). Reuse the stable activating variant
assembly and acetylation rates in U and T, without additional turnover
of the shared partners during this short recruitment window.

Supply PCGF5-AUTS2, RNF2, YAF2 and mixed CK2 with a competing PCGF6
cohort. Count assembled and p300-bound sets in the shared RNF2 balance.
Directly follow PCGF6 writing and the alternative H3 acetylation flux.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_prc7589 import core
from runs.contributions.l07_yaf2 import activating_variant, mixed_ck2, yaf2
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "prc15_ring2_yaf2_mixed_ck2", U)
bound = cell.stock(nucleus, "prc15_ring2_yaf2_mixed_ck2_p300", U)
parts: tuple[Component, ...] = activating_variant("7591", core, yaf2, mixed_ck2, assembled, bound)
# No preassembled cohort before recruitment.
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

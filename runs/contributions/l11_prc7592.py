"""R03 CPX-7592 follows the recommended PCGF5 composition over the alias.

The Description specifies suppressed RNF2 activity. PMID 25519132 supports
CK2 suppression and recruitment of p300 in PRC1-AUTS2. PMC5766968 reports
PCGF5 association with YAF2 and CK2 components in mouse ES cells. Assume
the CKIIA1 variant enters this state upon assembly without resolving ATP
cost, subunit multiplicities (0) or phosphorylation kinetics.

At matched RNF2-PCGF5 and YAF2 input, vary CKIIA1 alongside mixed CK2.
The two routes share their core, adaptor and p300. Count both assembled
and p300-bound sets against RNF2. Any H2AK119ub effect is indirect via
partner availability. Borrow assembly, recruitment and acetylation rates
in U and T from the other YAF2 routes over the same stable protein pulse.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_prc7589 import core
from runs.contributions.l07_ck2a1 import ck2a1
from runs.contributions.l07_yaf2 import activating_variant, yaf2
from runs.nuclear_inventory import cell, nucleus


assembled = cell.stock(nucleus, "prc15_ring2_yaf2_ck2a1", U)
bound = cell.stock(nucleus, "prc15_ring2_yaf2_ck2a1_p300", U)
parts: tuple[Component, ...] = activating_variant("7592", core, yaf2, ck2a1, assembled, bound)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

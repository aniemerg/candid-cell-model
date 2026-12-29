"""Route RING2-YAF2 into the CKIIA2-associated activating state.

CPX-2296 Description and roster (ECO:0005547). All (0) multiplicities
are unresolved. Assume one functional unit each of RING2-PCGF3-AUTS2,
YAF2 and CPX-2428. PMID 25519132 found CK2 suppression of PRC1 activity
and p300 recruitment in related AUTS2 complexes. Transfer the inhibited
configuration, with prior phosphorylation implicit. No direct H2AK119ub
production. A change to canonical output requires an indirect route,
such as p300 diverting H3K27 substrate from methylation.

At fixed RING2 and YAF2, CKIIA2 can recruit material otherwise available
for CPX-2298. Compare bound p300 with equal CKIIA1 and CKIIA2 supplies.
Use the existing synthetic assembly, recruitment and writing rates.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_ck2a2 import ck2a2
from runs.contributions.l07_rybp import ring2_core
from runs.contributions.l07_yaf2 import activating_variant, yaf2
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "ring2_yaf2_ck2a2", U)
bound = cell.stock(nucleus, "ring2_yaf2_ck2a2_p300", U)
parts: tuple[Component, ...] = activating_variant(
    "2296", ring2_core, yaf2, ck2a2, assembled, bound,
)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

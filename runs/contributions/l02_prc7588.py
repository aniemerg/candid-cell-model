"""CPX-7588 competes for RNF2 upstream of H2A writing.

Use Recommended name and Description (ECO:0005547) over the conflicting
PRC1.4 alias. The description explicitly suppresses RNF2 ligase activity.
Gao et al., PMID 25519132, show CK2 inhibition of RING1B and recruitment
of p300 in AUTS2 complexes. Thus this route can take RNF2 and RYBP away
from PRC1.6 while changing H3K27 acetylation through shared active p300.
No direct H2A writing or new CK2 phosphorylation step. Treat activation
as preconditioned. All roster multiplicities unresolved.

Use the single RING2 capture step in l05_prc7589. Mixed CK2 and the
other CK2 variants compete for the resulting core. No preassembled
cohort. Supply PCGF5-AUTS2, RYBP and mixed CK2 for the comparison.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_prc7589 import core
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_yaf2 import activating_variant, mixed_ck2
from runs.nuclear_inventory import cell, nucleus


assembled = cell.stock(nucleus, "prc15_ring2_rybp_mixed_ck2", U)
bound = cell.stock(nucleus, "prc15_ring2_rybp_mixed_ck2_p300", U)
parts: tuple[Component, ...] = (
    *activating_variant("7588", core, rybp, mixed_ck2, assembled, bound),
)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

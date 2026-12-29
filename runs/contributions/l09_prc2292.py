"""PRC1.3 with RNF2, RYBP and mixed CK2 competes for the AUTS2 core and p300.

CPX-2292 (Complex Portal, ECO:0005547, inferred): the CK2 alpha1
alpha2 holoenzyme CPX-2437, PCGF3 Q3KNV8, RYBP Q8N488, AUTS2 Q8WXX7
and RNF2 Q99496, copy numbers unresolved. PMID 25519132 (human
cells and reconstituted complexes): in AUTS2-containing PRC1, CK2
suppresses the H2A ligase activity of RING1B and AUTS2 recruits
P300, so the complex activates rather than represses. PMID 22325352
places RYBP or YAF2 in the PCGF3 complexes. No rate or copy number
is reported.

The preconditioned AUTS2:RNF2:PCGF3 core of l07_rybp already joins
RYBP with the CK2 alpha2 sets (l07_rybp) or alpha1 sets (l07_ck2a1),
and YAF2 with the mixed alpha1 alpha2 sets (l07_ring2_yaf2). The
RYBP form with mixed CK2 was missing. It is added with the shared
helper of l07_yaf2, so assembly and p300 capture use the same laws
as its siblings and only partner supply separates them.

Limiting part: by default the core, RYBP and mixed CK2 are all
optional inputs that start empty, so the variant is silent. With all
supplied the scarcest caps it. Competing assemblies: the other CK2
states draw the same core, the YAF2 forms draw the same mixed CK2,
and PRC1.1, 1.2 and 1.6 writers draw the same RYBP. What it does: no
H2A ubiquitination is assigned, following the suppressed state. The
assembled complex holds active p300 reversibly, and bound p300
acetylates H3K27 on the shared unmarked sites, in competition with
every other p300 client.

Compare H3K27 acetylation and RYBP-dependent H2AK119 writing at
equal core and RYBP across mixed CK2 supply. Count the complex once
in each partner total. CK2 phosphorylation of RNF2 is not a flux
here. Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_rybp import ring2_core, rybp
from runs.contributions.l07_yaf2 import activating_variant, mixed_ck2
from runs.nuclear_inventory import cell, nucleus

# Assumed, replaceable values come with the helper: joint capture at
# 1/(U U T) without dissociation over the interval, p300 binding at
# 1/(U T) with 2 T residence, and the l07_auts2 acetylation law.
assembled = cell.stock(nucleus, "ring2_rybp_mixed_ck2", U)
bound = cell.stock(nucleus, "ring2_rybp_mixed_ck2_p300", U)
parts: tuple[Component, ...] = (
    *activating_variant("2292", ring2_core, rybp, mixed_ck2, assembled, bound),
)
# Assembled counts one core, one RYBP and one mixed CK2 set. Bound adds one
# p300. The core, RYBP, mixed CK2 and p300 keep the policies their owners publish.
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

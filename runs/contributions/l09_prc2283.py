"""PRC1.3 with RING1A, RYBP and CK2 alpha2 recruits p300 and writes H3K27ac.

Complex Portal CPX-2283 (ECO:0005547, inferred): the CK2 alpha2
form CPX-2428, RING1 Q06587, PCGF3 Q3KNV8, RYBP Q8N488 and AUTS2
Q8WXX7, copy numbers unresolved. PMID 25519132 (human cells and
mouse brain, PRC1-AUTS2 preparations): CK2 in the complex suppresses
H2A ubiquitination and AUTS2 recruits p300, so the complex activates
transcription. That work used related preparations, and the
transfer to this exact roster is the portal's inference. PMID
22325352 and PMID 33202645 describe the variants. No rate is taken
from them.

The AUTS2:RING1A:PCGF3 core of l07_yaf2 already takes YAF2 with
mixed CK2 or CK2 alpha2, and RYBP with CK2 alpha1 (l07_aut2286).
RYBP with CK2 alpha2 was missing on this core. Add it with the
shared helper: one core, one RYBP and one CK2 alpha2 set commit to a
stable assembly, which captures p300 reversibly and then acetylates
free H3K27 sites. It writes no H2AK119ub. The CK2-bound state is
taken as already suppressed, with no phosphorylation modeled, as in
the sibling modules.

Which limits: every part is an optional input that is zero, so by
default nothing forms. With all supplied, the core limits, since
the other assemblies on it also commit it irreversibly. Competing draws: the
RYBP and CK2 alpha1 set of l07_aut2286 on core and RYBP, the YAF2
and CK2 alpha2 set of l07_ck2a2 on core and CK2 alpha2, the PCGF5
sets of l07_pcgf5 and l03_prc7587 on RYBP and CK2 alpha2, and the
RYBP ligase sets, l09_prc2273 among them, on RYBP. What the
assembly does: it moves p300 to H3K27 and raises H3K27ac, taking
free sites that H3K27 methylation also uses. The RING1A in the core
was already outside the free ligase pool. Silent without core, RYBP
and CK2 alpha2.

Compare H3K27ac and H2AK119ub at equal core across RYBP and CK2
alpha2. Count the assembly once in each partner total. Implemented
without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_ck2a2 import ck2a2
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_yaf2 import activating_variant, core
from runs.nuclear_inventory import cell, nucleus

# Assumed, the shared values of l07_yaf2: 1/(U U T) committed assembly,
# 1/(U T) p300 capture with 2 T residence, and the AUTS2 acetylation rate.
assembled = cell.stock(nucleus, "prc1_2283_assembled", U)
bound = cell.stock(nucleus, "prc1_2283_p300", U)
parts: tuple[Component, ...] = activating_variant("2283", core, rybp, ck2a2, assembled, bound)
# Core, RYBP, CK2 alpha2 and p300 keep the policies their owners publish.
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}

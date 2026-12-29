"""CPX-7584, the RING1-YAF2-CKIIA2 variant of non-canonical PRC1.5.

Complex Portal CPX-7584 (human table line 1139, ECO:0005547):
CPX-2428(0), RING1 Q06587(0), PCGF5 Q86SE9(0), YAF2 Q8IY57(0),
AUTS2 Q8WXX7(0); every copy number unresolved, so each partner is
counted as one functional preassembled set, as the whole YAF2 family
of routes in this cell does. PMID 25519132 supports CK2 suppression
of ligase activity and p300 recruitment in PRC1-AUTS2; PMID 33202645,
PMID 22325352 and PMID 35431798 are the complex's other references.
No phosphorylation rate, ATP cost or H2AK119ub flux is assigned.

What is distinct here. The cell already has the RNF2-PCGF5 core with
CKIIA1 (CPX-7592, l11_prc7592), the RING2-YAF2-CKIIA2 cohort
(l01_prc2296) and the RING1A core carrying PCGF3 (l07_yaf2). This
complex is the RING1A paralogue on a PCGF5 core with the CKIIA2
isoform, which no existing route builds, so only its core and its two
assembled stocks are new.

Which component is limiting, and what competes for the same stock.
Free YAF2 is the limiting adaptor: this route draws it from the one
`free_yaf2` pool of l07_yaf2, which the PCGF3 route there, CPX-7591
(l10_prc7591), CPX-7592 (l11_prc7592) and CPX-2296 (l01_prc2296) also
draw, under the single share policy published with that declaration.
The CKIIA2 sets come from the one pool in l07_ck2a2, shared with
CPX-2283 and CPX-2296. The new RING1A-PCGF5 core is this element's
own and starts empty, so supplying it diverts YAF2 and CKIIA2 from
those routes and nothing else.

What the completed assembly does. It takes p300 from the pool in
l07_auts2 reversibly and, while bound, acetylates unmarked histone
sites to the shared acetylated stock of the nuclear inventory, the
same reader step and rates the other YAF2 routes use. Any effect on
H2AK119ub is indirect, through partner availability, since the CK2
state here denotes an already suppressed ligase configuration rather
than a modelled phosphorylation.

Borrowed values. Assembly, p300 recruitment and acetylation rates in
U and T come unchanged from the other YAF2 routes through
`activating_variant`, over the same stable protein pulse; stable
assembly with reversible p300 binding is assumed for that interval.
Partners are closed preassembled sets with no supply or loss, as in
l07_yaf2, so the route is silent without a core pulse.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_ck2a2 import ck2a2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_yaf2 import activating_variant, yaf2
from runs.nuclear_inventory import cell, nucleus

core = cell.stock(nucleus, "auts2_ring1_pcgf5", U)
assembled = cell.stock(nucleus, "prc15_ring1_yaf2_ck2a2", U)
bound = cell.stock(nucleus, "prc15_ring1_yaf2_ck2a2_p300", U)
parts: tuple[Component, ...] = (
    # This element owns the RING1A-PCGF5 core, so its one share policy sits
    # here with the declaration; YAF2, CKIIA2 and p300 keep theirs with
    # l07_yaf2, l07_ck2a2 and l07_auts2.
    RemodelerAccess(pool=core).named("l09b_ring1_pcgf5_core_access"),
    *activating_variant("7584", core, yaf2, ck2a2, assembled, bound),
)
# Illustrative start: core and both assembled stocks empty, matching the
# default no-pulse convention of the other YAF2 routes. Compare assembled
# and p300-bound sets, and the YAF2 and CKIIA2 left for CPX-7592 and
# CPX-2296, across a 0.5 U core pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, assembled, bound)}

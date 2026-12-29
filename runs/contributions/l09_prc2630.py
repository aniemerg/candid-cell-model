"""Non-canonical PRC1.2 with RING1A and RYBP completes the four PCGF2 sets.

CPX-2630 (Complex Portal, ECO:0005547, inferred): PCGF2 P35227,
RING1 Q06587 and RYBP Q8N488, copy numbers unresolved. PMID 22325352
(human cells, affinity purification and chromatin mapping): PCGF2
and PCGF4 complexes hold either a CBX with a PHC, or RYBP or YAF2,
not both. PMID 33202645 reviews the variants. No assembly or writing
rate is taken from them.

PCGF2 has canonical sets (l07_canonical, l07_prc2594, l01_prc7534)
and three non-canonical ones: RING1A:YAF2 in l09_prc2260, RNF2:RYBP
in l09_prc2276 and RNF2:YAF2 in l09_prc2280. This is RING1A:RYBP,
from the free RING1A of l07_pcgf6, the free PCGF2 of l07_canonical
and the free RYBP of l07_rybp. One of each joins reversibly and only
the assembled set writes H2AK119ub on shared free H2A. The laws are
those of the other three, kept equal so that partner availability
is the only difference.

Which limits: by default PCGF2 and RYBP, both optional inputs that
start empty, while free RING1A stands at 1 U. With both supplied,
the scarcer of them. With equal rates the four sets divide PCGF2 by
the products of free RING and free reader, so a RYBP pulse moves
PCGF2 toward the two RYBP sets and a RING1A deficit toward the two
RNF2 sets. RYBP is also contested by the PCGF1, PCGF3, PCGF4, PCGF5
and PCGF6 variants and RING1A by every RING1A variant. The shared
substrate is free H2A and the product is H2AK119ub, which PR-DUB
erases and other writers make.

Compare the four non-canonical PCGF2 writer totals and H2AK119ub at
equal PCGF2 across RYBP, YAF2 and the two RING pools. Count the set
once in each partner total. Writing conserves H2A plus H2AK119ub.
Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import pcgf2
from runs.contributions.l07_pcgf6 import Assembly, Writer, ring1
from runs.contributions.l07_rybp import rybp
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class Pcgf2RingOneRybpAssembly(Assembly):
    source = (
        "CPX-2630, PMID 22325352. Assumed, the l07_pcgf6 values: "
        "1/(U U T) joint encounter and 2 T mean residence. One "
        "functional unit of each partner."
    )


class Pcgf2RingOneRybpWriter(Writer):
    source = (
        "CPX-2630. Borrow the common 0.15/(U T) basal H2AK119 "
        "writing of l07_pcgf6, charged ubiquitin buffered as there."
    )


active = cell.stock(nucleus, "prc12_ring1_rybp", U)
parts: tuple[Component, ...] = (
    Pcgf2RingOneRybpAssembly(ring=ring1, partners=pcgf2, reader=rybp,
                             active=active).named("l09b_assemble_2630"),
    Pcgf2RingOneRybpWriter(enzyme=active, available=h2a, modified=h2aub).named("l09b_write_2630"),
)
# RING1A, PCGF2, RYBP and free H2A keep the policies their owners publish.
start: dict[Stock, Quantity] = {active: 0 * U}

"""Non-canonical PRC1.2 with RING1A and YAF2 competes for PCGF2 and H2A.

Complex Portal CPX-2260 (ECO:0005547, inferred): PCGF2 P35227,
RING1 Q06587 and YAF2 Q8IY57, copy numbers unresolved. PMID 22325352
(human cells, affinity purification and chromatin mapping): PCGF2
and PCGF4 form PRC1 complexes that hold either a CBX with a PHC, or
RYBP or YAF2, never both. PMID 33202645 reviews the variants. No
assembly or writing rate is taken from them.

The cell had PCGF2 only in canonical sets with a CBX and a PHC
(l07_canonical, l07_prc2594, l01_prc7534), so nothing but those
could claim it. Add the non-canonical alternative with the existing
free RING1A, PCGF2 and YAF2. One of each joins reversibly, and only
the assembled set writes H2AK119ub on shared free H2A. The assembly
and writer laws are those of the PRC1.6 RING1A:YAF2 set in
l03_prc2550, kept equal so partner availability is the only
difference. A higher intrinsic rate for RYBP or YAF2 sets is not
assigned.

Which limits: by default PCGF2 and YAF2, both optional inputs that
are zero, while free RING1A stands at 1 U. With both supplied, the
scarcer of them. YAF2 is contested by the PCGF6, BCOR and CK2
variants, PCGF2 by the canonical CBX and PHC sets, and RING1A by
all RING1A variants. The shared substrate is free H2A and the
product is H2AK119ub, which PR-DUB erases and other writers also
make. Silent without PCGF2 and YAF2.

Compare H2AK119ub and canonical PCGF2 sets at equal PCGF2 across
YAF2 and CBX supply. Count the set once in each partner total.
Writing conserves H2A plus H2AK119ub. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import pcgf2
from runs.contributions.l07_pcgf6 import Assembly, Writer, ring1
from runs.contributions.l07_yaf2 import yaf2
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class Pcgf2Yaf2Assembly(Assembly):
    source = (
        "CPX-2260, PMID 22325352. Assumed, the l07_pcgf6 values: "
        "1/(U U T) joint encounter and 2 T mean residence. One "
        "functional unit of each partner."
    )


class Pcgf2Yaf2Writer(Writer):
    source = (
        "CPX-2260. Borrow the common 0.15/(U T) basal H2AK119 "
        "writing of l07_pcgf6, charged ubiquitin buffered as there."
    )


active = cell.stock(nucleus, "prc12_ring1_yaf2", U)
parts: tuple[Component, ...] = (
    Pcgf2Yaf2Assembly(ring=ring1, partners=pcgf2, reader=yaf2, active=active).named("assemble_2260"),
    Pcgf2Yaf2Writer(enzyme=active, available=h2a, modified=h2aub).named("write_2260"),
)
# RING1A, PCGF2, YAF2 and free H2A keep the policies their owners publish.
start: dict[Stock, Quantity] = {active: 0 * U}

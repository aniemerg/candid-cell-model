"""Non-canonical PRC1.2 with RNF2 and YAF2 competes for PCGF2, YAF2 and H2A.

CPX-2280 (Complex Portal, ECO:0005547, inferred): PCGF2 P35227,
YAF2 Q8IY57 and RNF2 Q99496, copy numbers unresolved. PMID 22325352
(human cells, affinity purification and chromatin mapping): PCGF2
and PCGF4 complexes hold either a CBX with a PHC, or RYBP or YAF2,
not both. PMID 33202645 reviews the variants. No assembly or writing
rate is taken from them.

PCGF2 already has canonical sets (l07_canonical, l07_prc2594,
l01_prc7534) and two non-canonical ones, RING1A:YAF2 in l09_prc2260
and RNF2:RYBP in l09_prc2276. This is the RNF2:YAF2 set, from the
free RNF2 of l07_ring2, the free PCGF2 of l07_canonical and the free
YAF2 of l07_yaf2. One of each joins reversibly and only the assembled
set writes H2AK119ub on shared free H2A. The laws are those of the
other two non-canonical PCGF2 sets, kept equal so that partner
availability is the only difference.

Which limits: by default PCGF2 and YAF2, both optional inputs that
start empty, while free RNF2 stands at 1 U. With both supplied, the
scarcer of them. With equal rates this set and l09_prc2260 split
PCGF2 and YAF2 in proportion to free RNF2 and free RING1A, and this
set and l09_prc2276 split PCGF2 and RNF2 in proportion to YAF2 and
RYBP. YAF2 is also contested by the PCGF1, PCGF4, PCGF6 and CK2
variants. The shared substrate is free H2A and the product is
H2AK119ub, which PR-DUB erases and other writers make.

Compare the three non-canonical PCGF2 writer totals and H2AK119ub at
equal PCGF2 across YAF2, RYBP and the two RING pools. Count the set
once in each partner total. Writing conserves H2A plus H2AK119ub.
Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import pcgf2
from runs.contributions.l07_pcgf6 import Assembly, Writer
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_yaf2 import yaf2
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class Pcgf2RnfYafAssembly(Assembly):
    source = (
        "CPX-2280, PMID 22325352. Assumed, the l07_pcgf6 values: "
        "1/(U U T) joint encounter and 2 T mean residence. One "
        "functional unit of each partner."
    )


class Pcgf2RnfYafWriter(Writer):
    source = (
        "CPX-2280. Borrow the common 0.15/(U T) basal H2AK119 "
        "writing of l07_pcgf6, charged ubiquitin buffered as there."
    )


active = cell.stock(nucleus, "prc12_rnf2_yaf2", U)
parts: tuple[Component, ...] = (
    Pcgf2RnfYafAssembly(ring=ring2, partners=pcgf2, reader=yaf2,
                        active=active).named("l09b_assemble_2280"),
    Pcgf2RnfYafWriter(enzyme=active, available=h2a, modified=h2aub).named("l09b_write_2280"),
)
# RNF2, PCGF2, YAF2 and free H2A keep the policies their owners publish.
start: dict[Stock, Quantity] = {active: 0 * U}

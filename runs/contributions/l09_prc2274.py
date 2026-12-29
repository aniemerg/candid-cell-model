"""Non-canonical PRC1.4 with RING1A and YAF2 competes for BMI1 and H2A.

Complex Portal CPX-2274 (ECO:0005547, inferred): BMI1 (PCGF4)
P35226, RING1 Q06587 and YAF2 Q8IY57, copy numbers unresolved. PMID
22325352 (human cells, affinity purification and chromatin mapping):
PCGF2 and PCGF4 form PRC1 complexes that hold either a CBX with a
PHC, or RYBP or YAF2, never both. PMID 33202645 reviews the
variants. No assembly or writing rate is taken from them.

l09_prc2273 gives PCGF4 its RING1A:RYBP set. This is the YAF2
alternative on the same free RING1A and PCGF4, with the free YAF2 of
l07_yaf2. One of each joins reversibly, and only the assembled set
writes H2AK119ub on shared free H2A. The laws are those of
l07_pcgf6, as in l03_prc2550 and l09_prc2260, kept equal so partner
availability is the only difference. No YAF2-specific rate is
assigned.

Which limits: by default PCGF4 and YAF2, both optional inputs that
are zero, while free RING1A stands at 1 U. With both supplied, the
scarcer of them. RYBP and YAF2 take the same place on RING1A, so
this set and l09_prc2273 split PCGF4 by adaptor supply. YAF2 is
also contested by the PCGF2, PCGF6, BCOR and CK2 variants, and
PCGF4 by the canonical CBX and PHC sets. The shared substrate is
free H2A and the product is H2AK119ub. Silent without PCGF4 and
YAF2.

Compare H2AK119ub and the RYBP set of l09_prc2273 at equal PCGF4
across YAF2. Count the set once in each partner total. Writing
conserves H2A plus H2AK119ub. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import pcgf4
from runs.contributions.l07_pcgf6 import Assembly, Writer, ring1
from runs.contributions.l07_yaf2 import yaf2
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class Pcgf4Yaf2Assembly(Assembly):
    source = (
        "CPX-2274, PMID 22325352. Assumed, the l07_pcgf6 values: "
        "1/(U U T) joint encounter and 2 T mean residence. One "
        "functional unit of each partner."
    )


class Pcgf4Yaf2Writer(Writer):
    source = (
        "CPX-2274. Borrow the common 0.15/(U T) basal H2AK119 "
        "writing of l07_pcgf6, charged ubiquitin buffered as there."
    )


active = cell.stock(nucleus, "prc14_ring1_yaf2", U)
parts: tuple[Component, ...] = (
    Pcgf4Yaf2Assembly(ring=ring1, partners=pcgf4, reader=yaf2, active=active).named("assemble_2274"),
    Pcgf4Yaf2Writer(enzyme=active, available=h2a, modified=h2aub).named("write_2274"),
)
# RING1A, PCGF4, YAF2 and free H2A keep the policies their owners publish.
start: dict[Stock, Quantity] = {active: 0 * U}

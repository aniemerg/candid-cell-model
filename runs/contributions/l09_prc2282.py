"""Non-canonical PRC1.4 with RNF2 and YAF2 competes for BMI1 and H2A.

Complex Portal CPX-2282 (ECO:0005547, inferred): BMI1 (PCGF4)
P35226, YAF2 Q8IY57 and RNF2 Q99496, copy numbers unresolved. PMID
22325352 (human cells, affinity purification and chromatin mapping):
PCGF2 and PCGF4 form PRC1 complexes that hold either a CBX with a
PHC, or RYBP or YAF2, never both. PMID 33202645 reviews the
variants. No assembly or writing rate is taken from them.

l09_prc2274 gives PCGF4 a RING1A:YAF2 set. This is the same set on
the other RING paralog, the free RNF2 of l07_ring2. One RNF2, PCGF4
and YAF2 join reversibly, and only the assembled set writes
H2AK119ub on shared free H2A. The laws are those of l07_pcgf6, as in
the PRC1.6 RNF2:YAF2 set of l07_ring2, kept equal so partner
availability is the only difference. No paralog-specific rate is
assigned.

Which limits: by default PCGF4 and YAF2, both optional inputs that
are zero, while free RNF2 stands at 1 U. With both supplied, the
scarcer of them. This set and l09_prc2274 split PCGF4 and YAF2 by
the free RNF2 and RING1A available. RNF2 is also drawn by the
canonical PCGF4 sets of l02_prc7546 and l07_cbx6 and by the PCGF6
and BCOR variants. The shared substrate is free H2A and the product
is H2AK119ub. Silent without PCGF4 and YAF2.

Compare H2AK119ub and the RING1A set of l09_prc2274 at equal PCGF4
and YAF2 across RNF2. Count the set once in each partner total.
Writing conserves H2A plus H2AK119ub. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import pcgf4
from runs.contributions.l07_pcgf6 import Assembly, Writer
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_yaf2 import yaf2
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class Pcgf4Rnf2Yaf2Assembly(Assembly):
    source = (
        "CPX-2282, PMID 22325352. Assumed, the l07_pcgf6 values: "
        "1/(U U T) joint encounter and 2 T mean residence. One "
        "functional unit of each partner."
    )


class Pcgf4Rnf2Yaf2Writer(Writer):
    source = (
        "CPX-2282. Borrow the common 0.15/(U T) basal H2AK119 "
        "writing of l07_pcgf6, charged ubiquitin buffered as there."
    )


active = cell.stock(nucleus, "prc14_ring2_yaf2", U)
parts: tuple[Component, ...] = (
    Pcgf4Rnf2Yaf2Assembly(ring=ring2, partners=pcgf4, reader=yaf2, active=active).named("assemble_2282"),
    Pcgf4Rnf2Yaf2Writer(enzyme=active, available=h2a, modified=h2aub).named("write_2282"),
)
# RNF2, PCGF4, YAF2 and free H2A keep the policies their owners publish.
start: dict[Stock, Quantity] = {active: 0 * U}

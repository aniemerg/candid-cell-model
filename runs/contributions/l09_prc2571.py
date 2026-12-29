"""Non-canonical PRC1.4 with RNF2 and RYBP competes for BMI1 and H2A.

Complex Portal CPX-2571 (ECO:0005547, inferred): BMI1 (PCGF4)
P35226, RYBP Q8N488 and RNF2 Q99496, copy numbers unresolved. PMID
22325352 (human cells, affinity purification and chromatin mapping):
PCGF2 and PCGF4 form PRC1 complexes that hold either a CBX with a
PHC, or RYBP or YAF2, never both. PMID 33202645 reviews the
variants. No assembly or writing rate is taken from them.

This completes the four PCGF4 sets without a CBX. l09_prc2273 and
l09_prc2274 use RING1A, l09_prc2282 uses RNF2 with YAF2, and this
one uses the free RNF2 of l07_ring2 with the free RYBP of l07_rybp.
One of each joins reversibly, and only the assembled set writes
H2AK119ub on shared free H2A. The laws are those of l07_pcgf6, kept
equal across the four so partner availability is the only
difference. No paralog-specific or adaptor-specific rate is
assigned.

Which limits: by default PCGF4 and RYBP, both optional inputs that
are zero, while free RNF2 stands at 1 U. With both supplied, the
scarcer of them. PCGF4 is split four ways by adaptor and RING
supply, and also goes to the canonical CBX and PHC sets. RYBP is
also drawn by the PCGF6, BCOR and CK2 variants. The shared substrate
is free H2A and the product is H2AK119ub. Silent without PCGF4 and
RYBP.

Compare H2AK119ub and the other three PCGF4 sets at equal PCGF4
across RYBP and RNF2. Count the set once in each partner total.
Writing conserves H2A plus H2AK119ub. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import pcgf4
from runs.contributions.l07_pcgf6 import Assembly, Writer
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class Pcgf4Rnf2RybpAssembly(Assembly):
    source = (
        "CPX-2571, PMID 22325352. Assumed, the l07_pcgf6 values: "
        "1/(U U T) joint encounter and 2 T mean residence. One "
        "functional unit of each partner."
    )


class Pcgf4Rnf2RybpWriter(Writer):
    source = (
        "CPX-2571. Borrow the common 0.15/(U T) basal H2AK119 "
        "writing of l07_pcgf6, charged ubiquitin buffered as there."
    )


active = cell.stock(nucleus, "prc14_ring2_rybp", U)
parts: tuple[Component, ...] = (
    Pcgf4Rnf2RybpAssembly(ring=ring2, partners=pcgf4, reader=rybp, active=active).named("assemble_2571"),
    Pcgf4Rnf2RybpWriter(enzyme=active, available=h2a, modified=h2aub).named("write_2571"),
)
# RNF2, PCGF4, RYBP and free H2A keep the policies their owners publish.
start: dict[Stock, Quantity] = {active: 0 * U}

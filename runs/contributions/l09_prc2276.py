"""Non-canonical PRC1.2 with RNF2 and RYBP competes for PCGF2, RYBP and H2A.

CPX-2276 (Complex Portal, ECO:0005547, inferred): PCGF2 P35227,
RYBP Q8N488 and RNF2 Q99496, copy numbers unresolved. PMID 22325352
(human cells, affinity purification and chromatin mapping): PCGF2
and PCGF4 complexes hold either a CBX with a PHC, or RYBP or YAF2,
not both. PMID 33202645 reviews the variants. No assembly or writing
rate is taken from them.

The cell holds PCGF2 in canonical sets with a CBX and a PHC
(l07_canonical, l07_prc2594, l01_prc7534) and in the non-canonical
RING1A:YAF2 set of l09_prc2260. This is the RNF2:RYBP alternative,
built from the free RNF2 of l07_ring2, the free PCGF2 of
l07_canonical and the free RYBP of l07_rybp. One of each joins
reversibly and only the assembled set writes H2AK119ub on shared
free H2A. Assembly and writer laws are those of l09_prc2260, kept
equal so that partner availability is the only difference between
the PCGF2 sets. No higher intrinsic rate is assigned to RYBP sets.

Which limits: by default PCGF2 and RYBP, both optional inputs that
start empty, while free RNF2 stands at 1 U. With both supplied, the
scarcer of them. PCGF2 is contested by the canonical sets and the
YAF2 set, RYBP by the PCGF1, PCGF3, PCGF5 and PCGF6 variants, RNF2
by every RNF2 variant. The shared substrate is free H2A and the
product is H2AK119ub, which PR-DUB erases and other writers make.

Compare H2AK119ub and the canonical PCGF2 sets at equal PCGF2 across
RYBP and CBX supply. Count the set once in each partner total.
Writing conserves H2A plus H2AK119ub. Implemented without execution.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import pcgf2
from runs.contributions.l07_pcgf6 import Assembly, Writer
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class Pcgf2RybpAssembly(Assembly):
    source = (
        "CPX-2276, PMID 22325352. Assumed, the l07_pcgf6 values: "
        "1/(U U T) joint encounter and 2 T mean residence. One "
        "functional unit of each partner."
    )


class Pcgf2RybpWriter(Writer):
    source = (
        "CPX-2276. Borrow the common 0.15/(U T) basal H2AK119 "
        "writing of l07_pcgf6, charged ubiquitin buffered as there."
    )


active = cell.stock(nucleus, "prc12_rnf2_rybp", U)
parts: tuple[Component, ...] = (
    Pcgf2RybpAssembly(ring=ring2, partners=pcgf2, reader=rybp,
                      active=active).named("l09b_assemble_2276"),
    Pcgf2RybpWriter(enzyme=active, available=h2a, modified=h2aub).named("l09b_write_2276"),
)
# RNF2, PCGF2, RYBP and free H2A keep the policies their owners publish.
start: dict[Stock, Quantity] = {active: 0 * U}

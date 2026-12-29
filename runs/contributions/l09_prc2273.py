"""Non-canonical PRC1.4 with RING1A and RYBP competes for BMI1 and H2A.

Complex Portal CPX-2273 (ECO:0005547, inferred): BMI1 (PCGF4)
P35226, RING1 Q06587 and RYBP Q8N488, copy numbers unresolved. PMID
22325352 (human cells, affinity purification and chromatin mapping):
PCGF2 and PCGF4 form PRC1 complexes that hold either a CBX with a
PHC, or RYBP or YAF2, never both. PMID 33202645 reviews the
variants. No assembly or writing rate is taken from them.

The cell had PCGF4 only in canonical sets with a CBX and a PHC
(l07_prc7517, l02_prc7546, l07_cbx6). Add the non-canonical
alternative with the existing free RING1A, PCGF4 and RYBP. One of
each joins reversibly, and only the assembled set writes H2AK119ub
on shared free H2A. The assembly and writer laws are those of the
PRC1.6 RING1A:RYBP set in l07_pcgf6, kept equal so partner
availability is the only difference. A higher intrinsic rate for
RYBP sets is not assigned.

Which limits: by default PCGF4 and RYBP, both optional inputs that
are zero, while free RING1A stands at 1 U. With both supplied, the
scarcer of them. RYBP is contested by the other RYBP sets, among
them the PCGF6, BCOR and CK2 variants, PCGF4 by the canonical CBX
and PHC sets, and RING1A by all RING1A variants. The shared
substrate is free H2A and the
product is H2AK119ub, which PR-DUB erases and other writers also
make. Silent without PCGF4 and RYBP.

Compare H2AK119ub and canonical PCGF4 sets at equal PCGF4 across
RYBP and CBX supply. Count the set once in each partner total.
Writing conserves H2A plus H2AK119ub. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import pcgf4
from runs.contributions.l07_pcgf6 import Assembly, Writer, ring1
from runs.contributions.l07_rybp import rybp
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class Pcgf4RybpAssembly(Assembly):
    source = (
        "CPX-2273, PMID 22325352. Assumed, the l07_pcgf6 values: "
        "1/(U U T) joint encounter and 2 T mean residence. One "
        "functional unit of each partner."
    )


class Pcgf4RybpWriter(Writer):
    source = (
        "CPX-2273. Borrow the common 0.15/(U T) basal H2AK119 "
        "writing of l07_pcgf6, charged ubiquitin buffered as there."
    )


active = cell.stock(nucleus, "prc14_ring1_rybp", U)
parts: tuple[Component, ...] = (
    Pcgf4RybpAssembly(ring=ring1, partners=pcgf4, reader=rybp, active=active).named("assemble_2273"),
    Pcgf4RybpWriter(enzyme=active, available=h2a, modified=h2aub).named("write_2273"),
)
# RING1A, PCGF4, RYBP and free H2A keep the policies their owners publish.
start: dict[Stock, Quantity] = {active: 0 * U}

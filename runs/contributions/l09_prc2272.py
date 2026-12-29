"""PRC1.1 with RNF2 and YAF2 shares the SKP1-loaded bridge with RING1.

CPX-2272 (Complex Portal, ECO:0005547, copy numbers unresolved):
SKP1, BCOR, YAF2, KDM2B, RNF2 and PCGF1 make the non-canonical
PRC1.1 RING2-PCGF1-YAF2 variant, an H2A Lys-119 monoubiquitin
ligase. PMID 22325352 (human cells, affinity purification): PCGF1
complexes hold RING1A or RNF2 with RYBP or YAF2. PMID 27568929 (in
vitro assembly and crystal structure): the KDM2B/SKP1 heterodimer
binds the PCGF1/BCORL1 heterodimer. No rate or copy number is
reported.

l09_prc7561 holds the RING1A form, and l09_bcor the SKP1 loading of
the BCOR-KDM2B-PCGF1 bridge. This is the RNF2 paralog on the same
loaded bridge and the same free YAF2, with the free RNF2 of l07_ring2. It
completes the four PCGF1 writers: RNF2 or RING1A with RYBP (l09_bcor,
l07_pcgf1) or with YAF2 (here, l09_prc7561).

Limiting parts. With equal rates the two YAF2 variants split loaded
bridges and YAF2 in proportion to free RNF2 and free RING1A, so RING
supply sets the share and the scarcer of loaded bridge and YAF2 sets
the total. RNF2 held here is taken from PRC1.3, 1.5 and 1.6 and from
the RYBP form of PRC1.1. The product followed is the shared
H2AK119ub pool.

Compare the two YAF2 writer totals and H2AK119ub at equal loaded
bridge and YAF2 as free RNF2 varies around its 1 U reference.
Hepatocyte SKP1 half-lives (PMID 29449567) are not mapped to T and
add no loss. Implemented without execution. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_yaf2 import yaf2
from runs.contributions.l09_bcor import loaded
from runs.contributions.l09_prc7561 import YafAssembly, YafWriter
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class RingTwoYafAssembly(YafAssembly):
    source = (
        "CPX-2272, PMID 22325352. One loaded bridge, one RNF2 and "
        "one YAF2. Borrow the RING1A variant values unchanged, "
        "1/(U² T) encounter and 2 T mean residence, so that only "
        "RING supply separates the paralogs. Assumed."
    )


class RingTwoYafWriter(YafWriter):
    source = (
        "CPX-2272 function text. Borrow the 0.15/(U T) write "
        "coefficient of the other PCGF1 writers with buffered "
        "charged ubiquitin. Equal activity of RNF2 and RING1A "
        "cores is assumed, adjustable."
    )


active = cell.stock(nucleus, "prc11_bcor_rnf2_yaf2", U)
parts: tuple[Component, ...] = (
    RingTwoYafAssembly(ring=ring2, partners=loaded, reader=yaf2,
                       active=active).named("l09b_assemble_2272"),
    RingTwoYafWriter(enzyme=active, available=h2a, modified=h2aub).named("l09b_write_2272"),
)
# Active counts one PCGF1, one BCOR-KDM2B targeting set, one SKP1, one RNF2
# and one YAF2. The loaded bridge keeps the policy in l09_bcor. RNF2,
# YAF2 and free H2A keep theirs.
start: dict[Stock, Quantity] = {active: 0 * U}

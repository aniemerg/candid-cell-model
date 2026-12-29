"""PRC1.1 with RING1 and YAF2 forms on a SKP1-loaded KDM2B bridge.

CPX-7561 (Complex Portal, ECO:0005547, copy numbers unresolved):
SKP1, RING1, BCOR, YAF2, KDM2B and PCGF1 make the non-canonical
PRC1.1 RING1-PCGF1-YAF2 variant, an H2A Lys-119 monoubiquitin ligase
that KDM2B places at unmethylated CpG islands. PMID 27568929 (in
vitro assembly and crystal structure): a minimal four-part complex
forms from a KDM2B/SKP1 heterodimer and a PCGF1/BCORL1 heterodimer.
PMID 22325352 (human cells, affinity purification): PCGF complexes
pair a RING with RYBP or YAF2. No rate or copy number is reported.

The cell holds the BCOR-KDM2B-PCGF1 bridge of l09_bcor and two RYBP
variants built on it, in l09_bcor with RNF2 and in l07_pcgf1 with
RING1. This is the YAF2 variant with RING1. It also makes the SKP1
subunit explicit: the KDM2B F-box of a bridge takes one nuclear SKP1
from the pool of l09_skp1, the same SKP1 that CUL1 scaffolds and
FBXO7 draw. Only a loaded bridge joins RING1 and YAF2 here. The two
RYBP variants keep their earlier form with SKP1 implicit in the
targeting sets, an inconsistency to settle if SKP1 supply is meant to
limit all of PRC1.1.

Limiting parts. Bridges, SKP1 and YAF2 start empty, so the variant
is silent by default. With all supplied, the smallest of bridge,
SKP1, free RING1A and YAF2 caps the assembly, and each is shared:
bridges with the RYBP variants, SKP1 with SCF assembly, RING1A with
PRC1.3, 1.5 and 1.6, YAF2 with the other YAF2 variants. The product
followed is the shared H2AK119ub pool, written from free H2A and
erased by the existing PR-DUB.

Compare gross H2AK119 writing and inactive SCF cores at equal bridge
and YAF2 supply across SKP1. Hepatocyte SKP1 half-lives of 42.9 and
41.0 h (PMID 29449567, total protein) are not mapped to T and add no
loss here. Implemented without execution. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_bcor as b
from runs.contributions.l07_pcgf6 import Assembly, Writer, ring1
from runs.contributions.l07_yaf2 import yaf2
from runs.contributions.l09_skp1 import SkpDocking, adaptor as skp1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class FboxLoading(SkpDocking):
    source = (
        "CPX-7561, PMID 27568929. One SKP1 per KDM2B F-box on a "
        "bridge. Borrow the l09_skp1 docking values, 1 T encounter "
        "at unit bridge and 2 T residence, as an assumption. Only a "
        "loaded bridge that has not joined a RING can lose SKP1."
    )


class YafAssembly(Assembly):
    source = (
        "CPX-7561, PMID 22325352. One loaded bridge, one RING1A and "
        "one YAF2. Borrow the PRC1.6 encounter of 1/(U² T) and 2 T "
        "mean residence used for the RYBP variants, assumed equal."
    )


class YafWriter(Writer):
    source = (
        "CPX-7561 function text. Borrow the 0.15/(U T) write "
        "coefficient of the RYBP variants with buffered charged "
        "ubiquitin. Equal stimulation by YAF2 and RYBP is assumed, "
        "adjustable. Existing PR-DUB erases the mark."
    )


loaded = cell.stock(nucleus, "pcgf1_bcor_kdm2b_skp1", U)
active = cell.stock(nucleus, "prc11_bcor_ring1a_yaf2", U)
parts: tuple[Component, ...] = (
    FboxLoading(adaptor=skp1, scaffold=b.bridge, core=loaded).named("l09b_prc11_skp1_loading"),
    YafAssembly(ring=ring1, partners=loaded, reader=yaf2, active=active).named("l09b_assemble_7561"),
    YafWriter(enzyme=active, available=h2a, modified=h2aub).named("l09b_write_7561"),
    # The loaded bridge is drawn by SKP1 release and by assembly.
    Access(pool=loaded).named("l09b_pcgf1_bcor_kdm2b_skp1_access"),
)
# Loaded counts one PCGF1, one BCOR-KDM2B targeting set and one SKP1. Active
# adds one RING1A and one YAF2. Bridge, SKP1, RING1A, YAF2 and free H2A keep
# the policies already published for them.
start: dict[Stock, Quantity] = {loaded: 0 * U, active: 0 * U}

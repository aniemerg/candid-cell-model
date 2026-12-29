"""PRC1.1 with BCORL1, RNF2 and RYBP assembles from two heterodimers.

CPX-2627 (Complex Portal, ECO:0005547): SKP1, BCORL1, KDM2B and
PCGF1 at one copy each with RNF2 and RYBP of unresolved copy number,
the non-canonical PRC1.1 RING2-PCGF1-RYBP variant, an H2A Lys-119
monoubiquitin ligase placed at unmethylated CpG islands by KDM2B.
PMID 27568929 (in vitro assembly and crystal structure): a minimal
four-part complex forms by combining a KDM2B/SKP1 heterodimer with a
BCORL1/PCGF1 heterodimer, and the BCORL1 PUFD with PCGF1 makes the
surface that KDM2B binds. PMID 22325352 (human cells, affinity
purification): PCGF1 complexes hold a RING with RYBP or YAF2. No rate
is reported.

The four BCOR writers use pooled BCOR-KDM2B targeting sets. BCORL1
has its own free pool in l04_bcorl1, so this variant is built from
explicit parts: the long KDM2B of l07_k36_cycle with the nuclear SKP1
of l09_skp1, the free BCORL1 with the free PCGF1 of l09_bcor, then
the two heterodimers together, then the free RNF2 of l07_ring2 and
the RYBP of l07_rybp.

Limiting parts. Free BCORL1 and nuclear SKP1 start empty, so the
variant is silent by default. With both supplied the scarcest of
KDM2B, SKP1, BCORL1, PCGF1, RNF2 and RYBP caps the writer, and each
is taken from another use: KDM2B from H3K36 demethylation, SKP1 from
SCF cores, BCORL1 from its CDH1 promoter footprint, PCGF1 from the
BCOR bridge, RNF2 and RYBP from the other PRC1 writers. KDM2B held
in a heterodimer or larger form is not counted as free demethylase.
That is an assumption, since the bound enzyme keeps its JmjC domain.
The product followed is the shared H2AK119ub pool.

Compare H3K36 demethylation extents, BCOR writer totals and H2AK119ub
at equal SKP1 across a BCORL1 pulse. Hepatocyte SKP1 half-lives of
42.9 and 41.0 h (PMID 29449567, total protein) are not mapped to T
and add no loss. Implemented without execution. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_bcorl1 import free as bcorl1
from runs.contributions.l07_k36_cycle import long_form as kdm2b
from runs.contributions.l07_pcgf6 import Assembly, Writer
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
from runs.contributions.l09_bcor import pcgf1
from runs.contributions.l09_skp1 import adaptor as skp1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class HeterodimerScaffold(Component):
    source = (
        "CPX-2627 stoichiometry and PMID 27568929 for the order: "
        "KDM2B with SKP1, BCORL1 with PCGF1, then the two "
        "heterodimers. Assumed, replaceable values borrowed from "
        "the BCOR bridge of l09_bcor: each pairing at 1/(U T) with "
        "2 T residence. Only a free heterodimer parts, and a "
        "scaffold that has joined a RING cannot come apart. All "
        "three pairings sit in one component, so the heterodimers "
        "need no separate sharing policy."
    )
    kdm2b: Stock = reads_amount(U)
    skp1: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    bcorl1: Stock = reads_amount(U)
    pcgf1: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.5 / T, nonnegative=True)
    join_reader = cycle(rate=pairing * kdm2b * skp1,
                        per_cycle=[move(1, kdm2b, reader), spend(1, skp1)])
    part_reader = cycle(rate=parting * reader,
                        per_cycle=[move(1, reader, kdm2b), form(1, skp1)])
    join_core = cycle(rate=pairing * bcorl1 * pcgf1,
                      per_cycle=[move(1, bcorl1, core), spend(1, pcgf1)])
    part_core = cycle(rate=parting * core,
                      per_cycle=[move(1, core, bcorl1), form(1, pcgf1)])
    dock = cycle(rate=pairing * reader * core,
                 per_cycle=[move(1, reader, scaffold), spend(1, core)], publish_extent=True)
    undock = cycle(rate=parting * scaffold,
                   per_cycle=[move(1, scaffold, reader), form(1, core)])


class BcorlAssembly(Assembly):
    source = (
        "CPX-2627, PMID 22325352. One four-part scaffold, one RNF2 "
        "and one RYBP. Borrow the PRC1.6 encounter of 1/(U² T) and "
        "2 T mean residence used by the BCOR writers, assumed equal."
    )


class BcorlWriter(Writer):
    source = (
        "CPX-2627 function text. Borrow the 0.15/(U T) write "
        "coefficient of the BCOR writers with buffered charged "
        "ubiquitin. Equal activity with BCORL1 or BCOR is assumed, "
        "adjustable. Existing PR-DUB erases the mark."
    )


reader, core, scaffold, active = states = tuple(cell.stock(nucleus, name, U) for name in (
    "kdm2b_skp1", "pcgf1_bcorl1", "pcgf1_bcorl1_kdm2b_skp1", "prc11_bcorl1_rnf2_rybp",
))
parts: tuple[Component, ...] = (
    HeterodimerScaffold(kdm2b=kdm2b, skp1=skp1, reader=reader, bcorl1=bcorl1, pcgf1=pcgf1,
                        core=core, scaffold=scaffold).named("l09b_bcorl1_scaffold"),
    BcorlAssembly(ring=ring2, partners=scaffold, reader=rybp,
                  active=active).named("l09b_assemble_2627"),
    BcorlWriter(enzyme=active, available=h2a, modified=h2aub).named("l09b_write_2627"),
    # The scaffold is drawn by its own undocking and by RING assembly.
    Access(pool=scaffold).named("l09b_pcgf1_bcorl1_kdm2b_skp1_access"),
)
# Reader counts one KDM2B and one SKP1. Core counts one BCORL1 and one PCGF1.
# Scaffold counts all four. Active adds one RNF2 and one RYBP. Free BCORL1,
# PCGF1 and long KDM2B gain a second draw here, so each has one policy
# published with its declaration. SKP1, RNF2, RYBP and free H2A keep theirs.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

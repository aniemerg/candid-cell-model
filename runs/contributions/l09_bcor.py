"""A BCOR-dependent PRC1.1 route to the shared H2A mark.

R03 Q6W2J9 row 496795 is contributes_to (IDA). BCOR alone is not
the catalytic RING. In human cells PMC9414116 connects the BCOR–PCGF1
interaction to recruitment of an enzymatic core at KDM2B targets.
Pool targeting competence with BCOR and select the RYBP/RNF2 variant.
No BCORL1 compensation or locus-specific targeting is inferred.

SKP1 is explicit. CPX-2354 and its three sibling entries list SKP1
in every PCGF1 variant, and PMID 27568929 (in vitro assembly and
crystal structure) shows a KDM2B/SKP1 heterodimer binding the
PCGF1/BCORL1 heterodimer. The KDM2B F-box of a bridge takes one
nuclear SKP1 from the pool of l09_skp1, which CUL1 scaffolds and
FBXO7 also draw. Only a loaded bridge joins a RING and a reader, in
all four PCGF1 writers: here, l07_pcgf1, l09_prc7561 and l09_prc2272.
Bridge order, PCGF1 before SKP1, is a bookkeeping choice and not a
structural claim. Nuclear free SKP1 starts empty, so a PRC1.1 pulse
now needs SKP1 as well as targeting sets. Hepatocyte SKP1 half-lives
(PMID 29449567) are not mapped to T and add no loss. The SKP1 step is
implemented without execution.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_pcgf6 import Assembly, Writer
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
from runs.contributions.l09_skp1 import SkpDocking, adaptor as skp1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class BCORBridge(Component):
    source = (
        "PMC9414116. One functional BCOR–KDM2B unit per PCGF1. Assume "
        "association over 1 T at unit input and 2 T mean free-bridge "
        "residence as in PRC1.6. Only unoccupied bridges can dissociate."
    )
    target: Stock = reads_amount(U)
    pcgf1: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    couple = cycle(
        rate=binding * target * pcgf1,
        per_cycle=[spend(1, target), spend(1, pcgf1), form(1, bridge)],
    )
    uncouple = cycle(
        rate=release * bridge,
        per_cycle=[spend(1, bridge), form(1, target), form(1, pcgf1)],
    )


class FboxLoading(SkpDocking):
    source = (
        "CPX-2354, PMID 27568929. One SKP1 per KDM2B F-box on a "
        "bridge. Borrow the l09_skp1 docking values, 1 T encounter "
        "at unit bridge and 2 T residence, as an assumption. Only a "
        "loaded bridge that has not joined a RING can lose SKP1."
    )


bcor = cell.stock(nucleus, "bcor_kdm2b_targeting_sets", U)
pcgf1 = cell.stock(nucleus, "available_pcgf1", U)
bridge = cell.stock(nucleus, "pcgf1_bcor_kdm2b", U)
# One PCGF1, one BCOR-KDM2B targeting set and one SKP1.
loaded = cell.stock(nucleus, "pcgf1_bcor_kdm2b_skp1", U)
active = cell.stock(nucleus, "prc11_bcor_rnf2_rybp", U)
coupling = BCORBridge(target=bcor, pcgf1=pcgf1, bridge=bridge)
# Borrow the PRC1.6 assembly law and writer coefficient with buffered
# ubiquitin. Only free RNF2 has ongoing renewal, owned by l07_ring2.
loading = FboxLoading(adaptor=skp1, scaffold=bridge, core=loaded).named("l09b_prc11_skp1_loading")
assembly = Assembly(ring=ring2, partners=loaded, reader=rybp, active=active).named("assemble_bcor")
writer = Writer(enzyme=active, available=h2a, modified=h2aub).named("write_bcor")
parts: tuple[Component, ...] = (
    coupling, loading, assembly, writer, Access(pool=bridge).named("bcor_bridge_access"),
    # Free PCGF1 has a second draw from the BCORL1 heterodimer in l09_prc2627. One policy, here.
    Access(pool=pcgf1).named("l09b_available_pcgf1_access"),
    # The loaded bridge is drawn by SKP1 release and by the four PCGF1 assemblies.
    Access(pool=loaded).named("l09b_pcgf1_bcor_kdm2b_skp1_access"),
)
# Add BCOR-competent sets to a shared RYBP pulse. PR-DUB returns the
# existing sites and compaction reads remaining H2Aub, not gross writing.
start: dict[Stock, Quantity] = {
    bcor: 0 * U, pcgf1: 0.5 * U, bridge: 0 * U, loaded: 0 * U, active: 0 * U}

"""A BCOR-dependent PRC1.1 route to the shared H2A mark.

R03 Q6W2J9 row 496795 is contributes_to (IDA). BCOR alone is not
the catalytic RING. In human cells PMC9414116 connects the BCOR–PCGF1
interaction to recruitment of an enzymatic core at KDM2B targets.
Pool targeting competence with BCOR and select the RYBP/RNF2 variant.
No BCORL1 compensation or locus-specific targeting is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_pcgf6 import Assembly, Writer
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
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


bcor = cell.stock(nucleus, "bcor_kdm2b_targeting_sets", U)
pcgf1 = cell.stock(nucleus, "available_pcgf1", U)
bridge = cell.stock(nucleus, "pcgf1_bcor_kdm2b", U)
active = cell.stock(nucleus, "prc11_bcor_rnf2_rybp", U)
coupling = BCORBridge(target=bcor, pcgf1=pcgf1, bridge=bridge)
# Borrow the PRC1.6 assembly law and writer coefficient with buffered
# ubiquitin. Only free RNF2 has ongoing renewal, owned by l07_ring2.
assembly = Assembly(ring=ring2, partners=bridge, reader=rybp, active=active).named("assemble_bcor")
writer = Writer(enzyme=active, available=h2a, modified=h2aub).named("write_bcor")
parts: tuple[Component, ...] = (
    coupling, assembly, writer, Access(pool=bridge).named("bcor_bridge_access"),
)
# Add BCOR-competent sets to a shared RYBP pulse. PR-DUB returns the
# existing sites and compaction reads remaining H2Aub, not gross writing.
start: dict[Stock, Quantity] = {bcor: 0 * U, pcgf1: 0.5 * U, bridge: 0 * U, active: 0 * U}

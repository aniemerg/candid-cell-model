"""Allow BCOR-bound PCGF1 to partition between RING paralogs.

Q9BSM1 IPI 650706 and 650709 report interactions with RING1A and
RNF2. doi:10.7554/eLife.18591 supports RYBP-enhanced activity in
reconstituted PCGF1 complexes. Extend this dependence to RING1A as
a hypothesis. Use equal rates to isolate allocation, without drawing
a second PCGF1 pool or attributing catalytic activity to BCOR.

Supply 0.5 U BCOR sets, RYBP and PCGF6 sets. Vary free PCGF1 around
its initial 0.5 U. Follow the two PRC1.1 writer totals and H2AK119ub.
Count PCGF1 once across free, BCOR bridge and both active assemblies.
The existing RING1A owner replaces only unassembled protein.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_bcor as b
from runs.contributions.l07_pcgf6 import Assembly, Writer, ring1
from runs.contributions.l07_rybp import rybp
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus

active = cell.stock(nucleus, "prc11_bcor_ring1a_rybp", U)
start: dict[Stock, Quantity] = {active: 0 * U}
assembly = Assembly(
    ring=ring1, partners=b.bridge, reader=rybp, active=active,
).named("assemble_bcor_ring1a")
writer = Writer(enzyme=active, available=h2a, modified=h2aub).named("write_bcor_ring1a")
parts: tuple[Component, ...] = (assembly, writer)

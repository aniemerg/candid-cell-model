"""CPX-2550 (inferred), GO:0140862 and Description, H2AK119 ligation.

Molecular architecture of polycomb repressive complexes (Biochem Soc Trans 45, 193) discusses alternative RYBP/YAF2 occupancy of
RING proteins. Use a single adaptor position per functional assembly.
The PCGF6 partner pool includes other targeting components. The roster's
(0) multiplicities remain unknown. Use the existing RING1A and RNF2
competition, with matched 2 T mean residence and 0.15/(U T) write rate
to isolate partner availability. Charged ubiquitin is buffered as for
CPX-2305. PR-DUB acts on the same marked pool.

At fixed YAF2 and PCGF6 pulses compare absence of this association to
its inclusion. CPX-2557 loses access to both shared partners while this
writer competes for the same free H2A. Count gross transfers separately
from retained marks.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_pcgf6 import Assembly, Writer, pcgf6, ring1
from runs.contributions.l07_yaf2 import yaf2
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus

active = cell.stock(nucleus, "prc16_ring1_yaf2", U)
assembly = Assembly(ring=ring1, partners=pcgf6, reader=yaf2, active=active).named("assemble_2550")
writer = Writer(enzyme=active, available=h2a, modified=h2aub).named("write_2550")
parts: tuple[Component, ...] = (assembly, writer)
start: dict[Stock, Quantity] = {active: 0 * U}

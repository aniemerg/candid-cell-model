"""CPX-7546 Description and GO:0140862, inferred RNF2-PCGF4-CBX4-PHC2.

Nucleosome-bound PRC1 catalytic module (doi:10.1038/nature13890)
supports the RING1B/BMI1 pairing. Apply l07_canonical's complete-set
requirement to this pulse to count only CBX4/PHC2-associated activity.
One allocation unit each leaves the roster (0) values unresolved.
Use shared free RNF2 supply and reversible assembly, with no extra
protein supply or loss while bound. Borrow 2 T mean residence and
0.15/(U T) activity for comparison, with charged ubiquitin buffered.
Shared H2AK119ub feeds existing erasure and compaction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import cbx4, complete, pcgf4, phc2
from runs.contributions.l07_ring2 import ring2
from runs.nuclear_inventory import cell, nucleus

active = cell.stock(nucleus, "prc1_7546", U)
parts: tuple[Component, ...] = complete("7546", ring2, pcgf4, cbx4, phc2, active)
start: dict[Stock, Quantity] = {active: 0 * U}

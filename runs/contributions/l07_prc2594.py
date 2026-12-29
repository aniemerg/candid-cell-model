"""CBX4 couples PCGF2 competition to the PHC1 pool.

CPX-2594 Description supports an epithelial context. Mouse chromodomain
binding studies (PMC1430336) show paralog-specific recognition of histone
peptides. Avoid equating peptide binding with ligase kinetics. Use the
l07_canonical matched basal model without a methyl requirement or a SUMO
reaction. Roster (0) counts are represented as functional sets.

With finite PCGF2 and PHC1, titrating the optional CBX4 stock from 0 to
0.5 U reallocates RING1A and PCGF2 from CPX-2601. It can also change
CPX-7548 assembly through PHC1 even though that complex uses RNF2.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import cbx4, complete, pcgf2, phc1, ring1
from runs.nuclear_inventory import cell, nucleus

active = cell.stock(nucleus, "prc1_2594", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = complete("2594", ring1, pcgf2, cbx4, phc1, active)

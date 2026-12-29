"""CPX-7534 Description and Identifiers. One functional equivalent per
partner is assumed. The roster (0) multiplicities remain unresolved.

doi:10.1038/s41594-024-01457-6 Fig 3, CBX8 binding to DNA and H3 in
reconstituted chromatin supports allowing access without a strict H3K27
gate. Extrapolation to PCGF2 is assumed. No compaction rate inferred.

Borrow l07_canonical reversible assembly at 1/(U³ T), 2 T residence
and l07_pcgf6 H2AK119 writing at 0.15/(U T). Only assembled complexes
catalyze. Supply CBX8 at fixed PCGF2 and PHC2 to change available
partners for other PRC1 assemblies. Include this stock once per partner
in the closed structural pulse. Writing conserves H2A + H2AK119ub.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import cbx8, complete, pcgf2, phc2
from runs.contributions.l07_ring2 import ring2
from runs.nuclear_inventory import cell, nucleus


active = cell.stock(nucleus, "prc1_7534", U)
parts: tuple[Component, ...] = complete("7534", ring2, pcgf2, cbx8, phc2, active)
start: dict[Stock, Quantity] = {active: 0 * U}

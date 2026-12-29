"""CPX-7517, a competing canonical PRC1 configuration.

R03 Description and roster (ECO:0005547). Reconstituted CBX8-PRC1
interacted with unmodified H3 (doi:10.1038/s41594-024-01457-6, Fig 3).
Do not require H3K27 methylation. Condensation data do not set a writing
rate. Compare adding 0.5 U each PCGF4 and CBX8 to 0.5 U each PCGF2,
CBX7 and PHC2. CPX-2601 shares both PHC2 and RING1A with this cohort.

Use one functional set per partner with (0) counts unresolved. Borrow
the shared canonical assembly and H2AK119ub rates without fitting a
paralog-specific advantage. Free partners return on dissociation.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import cbx8, complete, pcgf4, phc2
from runs.contributions.l07_pcgf6 import ring1
from runs.nuclear_inventory import cell, nucleus

active = cell.stock(nucleus, "prc1_7517", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = complete("7517", ring1, pcgf4, cbx8, phc2, active)

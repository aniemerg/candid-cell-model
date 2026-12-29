"""R-HSA-70994, Q99643. Human complex II structure PMID 37098072
places one SDHC alongside SDHD in the quinone-reducing complex.
Assume rapid insertion and processing after TOM as for SDHD.
Reuse its pairing and heme capture, and assembled loss in l03_sdhb.
No independent succinate or quinone chemistry by the anchor.

Replace the preformed anchor cohort with matching free SDHD and
heme. With loaded SDHB supplied, compare fumarate and QH2 formation
under shared TOM demand. Count one SDHC per TOM intermediate,
inserted chain, anchor, active II and cumulative II retirement.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_sdhd import c
from runs.contributions.l03_uqcrq import membrane_pulse


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = membrane_pulse("sdhc", c)

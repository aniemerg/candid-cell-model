"""OPM-O95747-Q13621. Richardson et al., PMC3114804, recombinant
NKCC2 N-terminus and transient human NKCC2 cell assay. Resolve
Thr105 as in the SPAK route. Other N-terminal marks are implicit.

Assume equal dilute activity to SPAK (1/(U² T)), rapid docking,
and no competition between distinct transporters for kinase time.
At given Ser130-only protomers vary WNK1 or WNK4 input to OXSR1
and compare apical Na depletion and ROMK return. SPAK and OXSR1
draw from one protomer pool. Both spend one ATP per conversion.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_wnk1 import kinase
from runs.contributions.l08_nkcc2 import SpakMark, basal, nkcc2, atp_c, adp_c


parts: tuple[Component, ...] = (
    SpakMark(spak=kinase, basal=basal, marked=nkcc2,
             donor=atp_c, spent=adp_c).named("oxsr1_nkcc2"),
)
start: dict[Stock, Quantity] = {}

"""Add a YAF2 exit to the same CKIIA1 pool used by RYBP.

CPX-2298 roster (CPX-914) and Description, ECO:0005547. The Ser168
inhibited RNF2 configuration follows PMC4323097 Table S1. Competition
for RNF2 is motivated by RING1B pull-down data in mouse ESCs
(doi:10.1038/s41467-023-42507-9). Equal, stable assembly in this
human cohort is an explicit assumption. No new H2A ligase flux.

Supply 0.5 U each RING2 core, CKIIA1 and RYBP, then add 0.5 U YAF2.
Both partners now compete even without mixed CK2. Follow both bound
p300 cohorts and their combined use of unmarked H3 sites.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_ck2a1 import ck2a1
from runs.contributions.l07_rybp import ring2_core
from runs.contributions.l07_yaf2 import activating_variant, yaf2
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "ring2_yaf2_ck2a1", U)
bound = cell.stock(nucleus, "ring2_yaf2_ck2a1_p300", U)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = activating_variant(
    "2298", ring2_core, yaf2, ck2a1, assembled, bound,
)

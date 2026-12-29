"""CBX6 permits an RNF2 branch without requiring the K27 reader signal.

CPX-7548 Description and mouse ESC occupancy experiments in
doi:10.1038/s41467-017-01464-w support H3K27me3-independent recruitment.
Use the basal canonical writer even after PRC2 stops. No absolute human
occupancy is transferred. The PHC1 requirement and effective activity
borrow the PHC2 approximation in l07_canonical. Roster (0) counts remain
unknown. One assembled set retains one functional unit from each pool.

Supply equal PCGF4, CBX6 and PHC1 cohorts (e.g. 0.5 U each) alongside
PCGF6 and YAF2. RNF2 partition can reduce the PCGF6 route even while
both complexes write H2AK119ub. The pre-existing CPX-7544 pool is separate.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_canonical import cbx6, complete, pcgf4, phc1
from runs.contributions.l07_ring2 import ring2
from runs.nuclear_inventory import cell, nucleus

active = cell.stock(nucleus, "prc1_7548", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = complete("7548", ring2, pcgf4, cbx6, phc1, active)

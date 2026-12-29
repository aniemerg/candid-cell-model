"""P56696 RHEA:29463. Select smooth muscle Kv7.4/7.5.
PMC7434985 supports an alternating 2:2 complex from A7r5 current
comparisons. Assume that configuration, without assigning all native
current to it. Omit cochlear homomers. Match the KCNQ2/3 encounter,
delivery, effective PIP2 sensitivity and outward transfer for an
illustrative comparison. No inference of mechanical tone.

Supply KCNQ5 and compare Na/K pump recovery as KCNQ4 varies after
a PLC pulse. Leave neuronal KCNQ3 absent for smooth muscle. Count
two KCNQ4 and two KCNQ5 per delivered channel, no renewal within
this cohort. Each outward K returns to the shared pump bath.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_kcnq3 import MChannel, pip2, potassium_in, potassium_out
from runs.contributions.l08_kcnq5 import five
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


four = cell.stock(cytosol, "available_kcnq4", U)
surface = cell.stock(cytosol, "surface_kcnq4_kcnq5", U)
# The two pair ports take KCNQ4 and KCNQ5 respectively.
route = MChannel(two=four, three=five, surface=surface, lipid=pip2,
                 inside=potassium_in, outside=potassium_out).named("smooth_kv745")
# Match the 2/T partner allocation of the KCNQ3/5 route.
parts: tuple[Component, ...] = (route, Access(pool=five).named("kcnq5_access"))
start: dict[Stock, Quantity] = {four: 0 * U, surface: 0 * U}

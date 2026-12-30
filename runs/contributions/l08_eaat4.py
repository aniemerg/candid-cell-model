"""P48664 RHEA:70699. Conditional cerebellar surface EAAT4 pulse.
Human transporter, PMID 7791878. Use apparent L-glutamate Km 2.49 µM
at 97 µM/U as in EAAT3. Exclude the aspartate value. Mim et al.,
J Gen Physiol 126:571 (2005), kinetic comparison at −80 to −90 mV
gives extrapolated turnover <3/s versus EAAT3 90/s. Choose illustrative
2:90 relative turnover at fixed inward drive. Do not map seconds to T
or pool the different preparations' glutamate affinities.

Compare residual glutamate available to GRM1 with matched EAAT3 or
EAAT4 sites. Tight apparent affinity need not imply rapid clearance.
Per inward glutamate count three Na and one H inward, one K outward.
No prediction of current, since uncoupled chloride flux is omitted.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_eaat3 import uptake_type, pools
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


carrier = cell.stock(cytosol, "surface_eaat4", U)
Uptake = uptake_type((2.49 / 97) * U, (1.6 * 2 / 90) / T)
route = Uptake(carrier=carrier, bath=pools.outside, inside=pools.glutamate,
                       no=pools.sodium_out, ni=pools.sodium_in, ko=pools.potassium_out,
                       ki=pools.potassium_in, ho=pools.h_out, hi=pools.h_in).named("eaat4")
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional pulse of active protomers in surface trimers."),
    degradation(carrier, 0.1 / T, source="Borrow EAAT3 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_eaat4_carrier_access"),
)

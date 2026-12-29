"""P43003 RHEA:70699. Optional glial EAAT1 protomers in surface trimers.
Arriza et al., PMID 7521911, COS7 radiolabel uptake, report 48 ± 10,
97 ± 4 and 62 ± 8 µM for EAAT1, EAAT2 and EAAT3 respectively. The
supplied 62 µM assignment for EAAT1 conflicts with that ordering.
Use 48/97 U at the shared bath mapping of 97 µM/U.

Compare bath glutamate depletion and Na/K pump recovery at equal
EAAT1 or EAAT2 sites. Each successful entry removes one glutamate,
three Na and one proton from the bath and returns one K. Reuse
the short inward gradient approximation without anion conductance.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_eaat3 import NeuronalUptake, pools
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


carrier = cell.stock(cytosol, "surface_eaat1", U)
route = NeuronalUptake(carrier=carrier, bath=pools.outside, inside=pools.glutamate,
                       no=pools.sodium_out, ni=pools.sodium_in, ko=pools.potassium_out,
                       ki=pools.potassium_in, ho=pools.h_out, hi=pools.h_in,
                       km=(48 / 97) * U).named("glial_eaat1")
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional assembled surface pulse."),
    degradation(carrier, 0.1 / T, source="Borrow EAAT2 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}

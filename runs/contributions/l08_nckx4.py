"""Q8NFF2 RHEA:69967. Optional olfactory NCKX4.
PMID 28053034 motivates ciliary Ca clearance in mouse sensory neurons.
Use l11_cnga4 bulk proxies on both sides, without inferring a local
voltage, ciliary volume, calmodulin adaptation or odor response.
PMID 26631410 supports similar high external K affinity for human
NCKX3 and NCKX4. Match the NCKX3 equal-volume reversible kinetics
for comparison, leaving absolute ciliary turnover unknown.

Vary surface NCKX4 after matched cAMP-driven entry via A2/A4/B1b.
Compare PMCA export and Na/K pump use. Each net calcium extrusion
adds one K to bath and four Na to cytosol, moving one net positive
charge inward. Count both sides of all three ion inventories.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_nckx3 import Nckx3, calcium, bath, sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


carrier = cell.stock(cytosol, "olfactory_ciliary_nckx4", U)
route = Nckx3(active=carrier, ni=sodium_in, no=sodium_out, ci=calcium, co=bath,
              ki=potassium_in, ko=potassium_out).named("olfactory_nckx4")
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional mature ciliary cohort."),
    degradation(carrier, 0.1 / T, source="Borrow NCKX3 10 T mean residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}

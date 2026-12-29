"""A conditional alpha2-beta1-gamma3 cohort competing for GYS1 and ATP.

CPX-5843 assigns P54646/Q9UGI9/Q9Y478 by paralogy (ECO:0005546).
In human muscle alpha2-beta2-gamma3 was prominent (doi:10.1113/
jphysiol.2006.120972). Do not infer native beta1 abundance. For an
isoform comparison replace equal initial amounts of alpha1-beta1-gamma3
with this active cohort and stop both supplies. Use the same gamma3 nucleotide dependence and
GYS1 chemistry to isolate phosphatase susceptibility.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_flow
from runs.contributions.l10_ampk import inhibited
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l06_aars1 import amp
from runs.contributions.l10_gamma3 import GammaThreeBrake
from runs.contributions.l10_glycogen import complex_gys1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaTwoSensitivity(Component):
    source = (
        "PMID 26635351 Fig 6, recombinant heterotrimers exposed to PP2A, "
        "including beta2-gamma3 but no beta1-gamma3 pair. Reported ~25-fold "
        "difference in phosphatase sensitivity is not a rate ratio. Borrow "
        "only the direction, assuming twofold faster active-state loss at "
        "the same nucleotide protection and effective phosphatase abundance."
    )
    deactivation: Flow = reads_flow(U / T)
    susceptibility = parameter(2, nonnegative=True)
    modify = control(target=deactivation, replace=deactivation.baseline * susceptibility)


active = cell.stock(cytosol, "active_ampk_a2b1g3", U)
inactive = cell.stock(cytosol, "deactivated_ampk_a2b1g3", U)
brake = GammaThreeBrake(
    active=active, inactive=inactive, target=complex_gys1,
    inhibited=inhibited, atp=atp_c, adp=adp_c, signal=amp,
).named("alpha2_gamma3")
sensitivity = AlphaTwoSensitivity(deactivation=brake.deactivate)
supply = synthesis(
    active, 0 * U / T, source="Optional active pulse with no ongoing supply or activation by default.",
)
parts: tuple[Component, ...] = (
    brake, sensitivity, supply,
    degradation(active, 0.1 / T, source="Assume 10 T lifetime as in l10_ampk."),
    degradation(inactive, 0.1 / T, source="Assume equal turnover after deactivation."),
)
start: dict[Stock, Quantity] = {active: 0 * U, inactive: 0 * U}

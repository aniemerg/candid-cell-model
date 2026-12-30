"""P43005 RHEA:70699. Human EAAT3 uptake in transfected COS7 cells
(PMID 7521911) gives an apparent glutamate Km of 62 µM versus 97 µM
for EAAT2 in the same comparison. Set 97 µM/U in this illustrative
bath to match l11_eaat2's 1 U midpoint. Do not average the separate
30 µM value (PMID 7914198) into the matched comparison.

Use an optional neuronal surface cohort. Uptake removes glutamate
available to GRM1 and supplies the cytosolic VGLUT1 pool. Count sites
per active protomer. Maintain inward drive for a short pulse only,
omitting reverse mode and uncoupled anion conductance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l11_eaat2 as pools
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def uptake_type(affinity: Quantity, maximum_rate: Quantity):
    class NeuronalUptake(Component):
        source = (
            "Borrow EAAT2 starting ion scales and saturated 1.6/T per site "
            "so affinity and transporter amounts determine differences. "
            "Use a single sodium saturation term despite 3:1 stoichiometry."
        )
        carrier: Stock = reads_amount(U)
        bath: Stock = reads_amount(U)
        inside: Stock = reads_amount(U)
        no: Stock = reads_amount(U)
        ni: Stock = reads_amount(U)
        ko: Stock = reads_amount(U)
        ki: Stock = reads_amount(U)
        ho: Stock = reads_amount(U)
        hi: Stock = reads_amount(U)
        turnover = parameter(maximum_rate, nonnegative=True)
        km = parameter(affinity, within=(0.001, 1000))
        _ions = (no / (no + 3 * U)) * (ki / (ki + 2 * U)) * (ho / (ho + 1 * U))
        enter = cycle(rate=turnover * carrier * _ions * bath / (bath + km),
                      per_cycle=[move(1, bath, inside), move(3, no, ni), move(1, ho, hi), move(1, ki, ko)],
                      publish_extent=True)

    return NeuronalUptake


NeuronalUptake = uptake_type((62 / 97) * U, 1.6 / T)


carrier = cell.stock(cytosol, "surface_eaat3", U)
route = NeuronalUptake(carrier=carrier, bath=pools.outside, inside=pools.glutamate,
                       no=pools.sodium_out, ni=pools.sodium_in, ko=pools.potassium_out,
                       ki=pools.potassium_in, ho=pools.h_out, hi=pools.h_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="No additional membrane delivery during the pulse."),
    degradation(carrier, 0.1 / T, source="Borrow EAAT2 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_eaat3_carrier_access"),
)

"""Plasma membrane quinone reduction competes with thioredoxin reduction.

The cytosolic face of the plasma membrane has its own finite CoQ pulse.
Do not draw directly from mitochondrial respiratory Q. Compare an equal
NADPH pulse with different active membrane FSP1. One reducing equivalent
pair moves per turnover. No lipid damage or cell fate is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceQuinoneReduction(Component):
    source = (
        "R03 Q9BRQ8 IDA 649137–8, 649148–9 and 649165, stoichiometry "
        "RHEA:46164 (IEA 649135). PMCID PMC10709417 purified FSP1 with "
        "NADPH and CoQ2 motivates the donor choice. Extrapolate to membrane "
        "CoQ10 with no NADH route in this limited scenario. Assume bound "
        "flavin, buffered protons and 2 T donor residence at unit Q and FSP1."
    )
    active: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * active * donor * oxidized,
        per_cycle=[move(1, oxidized, reduced), move(1, donor, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "pm_active_aifm2", U)
quinone = cell.stock(cytosol, "pm_ubiquinone", U)
quinol = cell.stock(cytosol, "pm_ubiquinol", U)
reaction = SurfaceQuinoneReduction(
    active=active, oxidized=quinone, reduced=quinol, donor=nadph, product=nadp,
)
supply = synthesis(active, 0.05 * U / T, source="Assume production, flavin loading and membrane delivery.")
loss = degradation(active, 0.05 / T, source="Assume mean lifetime 20 T at steady 1 U.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Synthetic fully oxidized starting cohort.
start: dict[Stock, Quantity] = {active: 1 * U, quinone: 1 * U, quinol: 0 * U}

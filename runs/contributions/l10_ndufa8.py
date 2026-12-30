"""NDUFA8 incorporation upstream of active respiratory complex I.

R03 P51970 GO:0045271 (IDA 299666–7, including PMID 27626371).
doi:10.3389/fmolb.2021.798353 Fig 2 places this accessory subunit in
the proximal membrane arm, P_P-a module. Matrix here indexes the associated
membrane system as in l10_respiration. Folded NDUFA8 faces the intermembrane
space. The precursor is a lumped set of other required subunits, not an
isolated physical intermediate. No claim about exact order of assembly.

Compare reduced A8 supply at fixed precursor supply. Existing cores remain
available for NDUFA7 incorporation. Only A8-bearing cores with or without A7 consume NADH
and produce ubiquinol. One A8 passes from free stock to core and optionally to
A7-stabilized complex before retirement. Assume no recycling on loss.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l10_complex_i import core, precursor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembraneArmAssembly(Component):
    source = (
        "R03 P51970 membership as above. Assume one mature A8 per core. "
        "Choose 0.2/(U T) so unit free stocks initially match the illustrative "
        "0.2 U/T supply of precursor. Share A8 between incorporation and loss."
    )
    ready: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(ready, capacity=ceiling * ready, grant=proportional)
    incorporate = cycle(
        rate=activity * ready * partner,
        per_cycle=[spend(1, ready), spend(1, partner), form(1, product)],
        publish_extent=True,
    )


a8 = cell.stock(matrix, "assembly_ready_ndufa8", U)
assembly = MembraneArmAssembly(ready=a8, partner=precursor, product=core)
supply = synthesis(
    a8, 0.3 * U / T, source="Lump translation, import and folding. Balance initial assembly and loss.",
)
loss = degradation(a8, 0.1 / T, source="Assume free mature subunit lifetime 10 T.")
parts: tuple[Component, ...] = (assembly, supply, loss)
start: dict[Stock, Quantity] = {a8: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ndufa8 = measured_lifetime("NDUFA8", a8)
parts = life_ndufa8.renew(parts)
start.update(life_ndufa8.start)

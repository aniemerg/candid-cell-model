"""Effective zinc redistribution in a HeLa-like pulse only.

R03 Q8N1S5 row 537493 ISS is by similarity. Human HeLa knockdown
doi:10.3389/fcell.2022.895433 Fig 2D increased nuclear zinc. Test
regulator-dependent mobilization into the existing cytosolic pool.
The endpoint does not establish direct nuclear membrane conductance.
Cell Reports PII S2211124726008594 supports ER/Golgi manganese and
context-dependent iron transport, so avoid constitutive zinc uptake
and do not extrapolate the HeLa pool change across cell types.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zinc import mobile
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Mobilization(Component):
    source = (
        "Q8N1S5 GO:0005634. Index the nucleus-associated ZIP11 cohort "
        "at the source pool. Lump indirect buffering and redistribution "
        "into forward transfer during a pulse. Assume 2 T mobilization "
        "time at 1 U active protein, comparable to lysosomal competition."
    )
    regulator: Stock = reads_amount(U)
    exchangeable: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    efficiency = parameter(0.5 / (U * T), nonnegative=True)
    export = flow(source=exchangeable, target=available,
                  rate=efficiency * regulator * exchangeable, publish_total=True)


regulator = cell.stock(nucleus, "associated_zip11", U)
exchangeable = cell.stock(nucleus, "mobilizable_zinc", U)
route = Mobilization(regulator=regulator, exchangeable=exchangeable, available=mobile)
parts: tuple[Component, ...] = (
    route,
    synthesis(regulator, 0 * U / T, source="Only pulse-associated protein supplied."),
    degradation(regulator, 0.1 / T, source="Assume 10 T association lifetime."),
)
# Add the nuclear pulse to the zinc balance. Compare ZNG1 loading or
# lysosomal uptake with the same initial zinc but no associated protein.
start: dict[Stock, Quantity] = {regulator: 0 * U, exchangeable: 0 * U}

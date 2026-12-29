"""An optional receptor cohort with shared glutamate exposure.

Supply 1 U of each subunit and 1 U external glutamate. Compare lower
GluK4 supply or slower delivery at equal ligand. Follow open occupancy
and l10_nak pump turnover. The Na component of an assumed inward drive
does not give voltage, total current or a neuronal firing prediction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_eaat2 import outside as glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KainateAssembly(Component):
    source = (
        "CPX-8634 Identifiers (ECO:0005546, paralogy). PMID 34706237 "
        "single-molecule imaging supports four distinct subunit types. "
        "Treat this particular 1:1:1:1 roster as hypothetical. Pool "
        "intermediates into one assembly event. Assume stable protein "
        "over a pulse and 1 T delivery comparable to assembly at unit inputs."
    )
    k1: Stock = reads_amount(U)
    k2: Stock = reads_amount(U)
    k3: Stock = reads_amount(U)
    k4: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=association * k1 * k2 * k3 * k4,
        per_cycle=[spend(1, k1), spend(1, k2), spend(1, k3), spend(1, k4), form(1, assembled)],
        publish_extent=True,
    )
    deliver = flow(source=assembled, target=closed, rate=transit * assembled, publish_total=True)


class KainateOpening(Component):
    source = (
        "CPX-8634 Description, glutamate-gated cation channel. Treat "
        "external glutamate as a nondepleted signal for this channel. Fold fast binding and desensitization "
        "into effective reversible occupancy, half open at 1 U ligand. "
        "Assume relaxation faster than delivery and 0.3 U Na/T per "
        "open unit at 3 U external Na, comparable to SNAT1 uptake."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    activation = parameter(2 / (U * T), nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    activate = flow(source=closed, target=opened, rate=activation * ligand * closed)
    close = flow(source=opened, target=closed, rate=closure * opened)
    entry = flow(source=outside, target=inside, rate=permeability * opened * outside, publish_total=True)


k1, k2, k3, k4 = (cell.stock(cytosol, f"gluk{i}", U) for i in range(1, 5))
assembled = cell.stock(cytosol, "gluk1234_assembled", U)
closed = cell.stock(cytosol, "gluk1234_closed", U)
opened = cell.stock(cytosol, "gluk1234_open", U)
assembly = KainateAssembly(k1=k1, k2=k2, k3=k3, k4=k4, assembled=assembled, closed=closed)
channel = KainateOpening(
    closed=closed, opened=opened, ligand=glutamate, outside=sodium_out, inside=sodium_in,
)
parts: tuple[Component, ...] = (assembly, channel)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (k1, k2, k3, k4, assembled, closed, opened)
}

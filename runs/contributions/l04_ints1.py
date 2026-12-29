"""PMC10866050 Fig 3B, human Integrator architecture. INTS5:INTS8
contacts INTS1 and INTS2 in the INTS1:INTS2:INTS7 backbone. Assume
a single scaffold forms before either snRNA or PP2A engagement.
The mobile scaffold contains neither INTS11 nor PP2A until recruited.

Compare limiting backbone at equal shoulder for U2 readthrough and
PP2A capture. Each scaffold carries one backbone and one shoulder,
including the U1, U2 and INTS6-associated states. Totals are closed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus


class IntegratorScaffold(Component):
    source = "Assume 1 T unit docking and 10 T residence on the Integrator lifetime scale."
    backbone: Stock = reads_amount(U)
    shoulder: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=capture * shoulder * backbone,
                 per_cycle=[move(1, shoulder, scaffold), spend(1, backbone)], publish_extent=True)
    split = cycle(rate=release * scaffold,
                  per_cycle=[move(1, scaffold, shoulder), form(1, backbone)])


backbone = cell.stock(nucleus, "ints1_ints2_ints7", U)
shoulder = cell.stock(nucleus, "ints5_ints8_module", U)
scaffold = cell.stock(nucleus, "integrator_backbone_shoulder", U)
parts: tuple[Component, ...] = (
    IntegratorScaffold(backbone=backbone, shoulder=shoulder, scaffold=scaffold),
)
start: dict[Stock, Quantity] = {backbone: 0 * U, shoulder: 0 * U, scaffold: 1 * U}

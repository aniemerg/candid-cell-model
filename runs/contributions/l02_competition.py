"""Optional pulse of other cytosolic clients ready for CCT delivery.

All rates and amounts are illustrative. Empty stocks exclude this pulse from
the reference run. Endogenous client load remains unknown.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l02_folding import cct
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OtherClients(Component):
    source = (
        "R03 P50990 Reactome 561098 (association during biosynthesis, TAS), "
        "561093 (tubulin folding intermediates, IEA) and 561107 (G-protein "
        "beta folding, TAS) motivate a pooled non-ACTB cohort. Assume one "
        "shared CCT slot per client until release. Upstream delivery and "
        "energy are implicit. Release leaves the folding outcome unresolved."
    )
    ready: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * ready * free,
        per_cycle=[spend(1, ready), spend(1, free), form(1, bound)],
    )
    release = cycle(
        rate=turnover * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, released)],
    )


waiting = cell.stock(cytosol, "other_cct_clients_ready", U)
occupied = cell.stock(cytosol, "other_cct_clients_bound", U)
done = cell.stock(cytosol, "other_cct_clients_released", U)
clients = OtherClients(ready=waiting, free=cct, bound=occupied, released=done)
parts: tuple[Component, ...] = (clients,)
start: dict[Stock, Quantity] = {waiting: 0 * U, occupied: 0 * U, done: 0 * U}

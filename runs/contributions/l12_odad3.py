"""Reactome 99 R-HSA-9993680. Resolve delivery of ODAD3 before
ODAD1 binding in l12_dnaaf19. In a motile cilium pulse substitute
cytosolic ODAD3 for the preloaded ciliary amount. Count both pools,
core, docking_set, equipped and used against input and cytosolic loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l12_dnaaf19 import odad3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DockingSubunitEntry(Component):
    source = (
        "Assume permissive gate and 1 T effective entry, matching DRC1:2 "
        "delivery. Carrier and transit intermediates unresolved. Restrict "
        "loss to uncommitted cytosolic protein. Allow up to two cytosolic "
        "pool equivalents per T including loss."
    )
    available: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=available, target=delivered, rate=transit * available, publish_total=True)


available = cell.stock(cytosol, "available_odad3", U)
entry = DockingSubunitEntry(available=available, delivered=odad3)
parts: tuple[Component, ...] = (
    entry,
    synthesis(available, 0 * U / T, source="Optional pulse only unless sustained supply specified."),
    degradation(available, 0.05 / T, source="Borrow 20 T motor lifetime for free cargo."),
)
start: dict[Stock, Quantity] = {available: 0 * U}

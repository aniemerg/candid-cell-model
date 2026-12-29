"""Reactome R-HSA-9969545, restrict to b/e in airway cells.
doi:10.1038/s41586-023-06140-2 resolves human b/e with a common
heavy chain and DNALI1 homodimer. Use one DNAH7 plus one complete
accessory set including two DNALI1 chains. Pool b/e without adding
a second docking site to the existing CCDC39 comparison. Exclude
centrin-containing g arms. Assume TTC12 dependence as for a/c.

Vary free DNAH7 at limiting DNALI1. Compare DNAH3 completion and
outer arm train use. One set and one DNAH7 travel together through
the existing cargo, train, delivered and installed motor states.
Use raw inputs instead of supplying preformed DNAH7 arms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_dnah7 import cargo
from runs.contributions.l12_ida_ac import accessory
from runs.contributions.l12_ttc12 import factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Dnah7Completion(Component):
    source = __doc__
    heavy: Stock = reads_amount(U)
    set_d: Stock = reads_amount(U)
    ttc12: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    # Same illustrative 1/T maturation at unit TTC12 and light set as a/c.
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    prepare = cycle(rate=assembly * heavy * set_d * ttc12,
                    per_cycle=[move(1, heavy, ready), spend(1, set_d)], publish_extent=True)


heavy = cell.stock(cytosol, "available_dnah7", U)
parts: tuple[Component, ...] = (
    Dnah7Completion(heavy=heavy, set_d=accessory, ttc12=factor, ready=cargo),
)
start: dict[Stock, Quantity] = {heavy: 0 * U}

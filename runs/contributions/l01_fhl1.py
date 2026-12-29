"""PMID 18281375 human atrial association and CHO coexpression.
Isolate the reported increase in slow inactivation at fixed channel
number and outward drive. Omit changes in peak current density and
activation voltage. Compare late K efflux and pump recovery with
different free FHL1. Count four KCNA5 chains and one FHL1 equivalent
per refractory channel, including loss of both at retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_kcna5 import opened, closed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AtrialInactivation(Component):
    source = (
        "Represent incremental slow loss of conductance by one effective "
        "FHL1 capture per open tetramer. Assume 0.25/T at unit FHL1, "
        "fourfold slower than closure. Assume 5 T mean recovery into "
        "closed pool. No binding-state specificity inferred from currents."
    )
    scaffold: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    unavailable: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    slow = parameter(0.25 / (U * T), nonnegative=True)
    recovery = parameter(0.2 / T, nonnegative=True)
    close = cycle(rate=slow * scaffold * conducting,
                  per_cycle=[move(1, conducting, unavailable), spend(1, scaffold)], publish_extent=True)
    return_free = cycle(rate=recovery * unavailable,
                        per_cycle=[move(1, unavailable, resting), form(1, scaffold)])


free = cell.stock(cytosol, "atrial_available_fhl1", U)
held = cell.stock(cytosol, "fhl1_kcna5_slow_inactive", U)
parts: tuple[Component, ...] = (
    AtrialInactivation(scaffold=free, conducting=opened, unavailable=held, resting=closed),
    Access(pool=free).named("fhl1_access"),
    Access(pool=held).named("fhl1_kcna5_access"),
    synthesis(free, 0 * U / T, source="Optional atrial scaffold supply."),
    degradation(free, 0.05 / T, source="Assume free lifetime matches Kv1.5."),
    degradation(held, 0.05 / T, source="Match existing 20 T surface residence for the complex."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

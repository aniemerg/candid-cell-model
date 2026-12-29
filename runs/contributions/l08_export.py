"""Finite transport shared by the two mature nuclear RNA cohorts.

R03 CPX-2433 Description and GO:0006406 motivate bulk mRNA export via
cargo and FG-nucleoporin contacts. Evidence ECO:0005546 is by paralogy.
Use a generic carrier equivalent per message, with no measured specificity,
occupancy or timing implied. Lump passage and unloading into departure.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, flow, function, parameter, proportional,
    reads_amount, share,
)
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions.transcription import actb, aldh2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


@function(units_of="request")
def export_grant(request: Quantity, other: Quantity, capacity: Quantity) -> Quantity:
    """Smooth saturation. Both requests receive the same fraction of demand."""
    total = request + other + capacity
    return request * (capacity / total) if total.value else request


class CarrierCycle(Component):
    source = (
        "CPX-2433 Description. Assume the sole draw on each mature pool is "
        "its Transcript.export. Limit these existing flows and debit their "
        "combined grant once. Assume unloaded carriers return independently."
    )
    available: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    recycling = parameter(0.75 / T, nonnegative=True)

    # Reuse the bound transport parameters, including per-gene overrides.
    _a = actb.transport * first
    _b = aldh2.transport * second
    # Assume the reference 1 U of pore-associated NUP98 supports full
    # capacity. Priming alone leaves the site accessible until release.
    _capacity = ceiling * available * ((resident + primed) / (1 * U))
    _actb = export_grant.of(_a, _b, _capacity)
    _aldh2 = export_grant.of(_b, _a, _capacity)
    limit_actb = share(first, capacity=_actb, grant=proportional)
    limit_aldh2 = share(second, capacity=_aldh2, grant=proportional)
    depart = flow(source=available, target=spent, rate=_actb + _aldh2, publish_total=True)
    recycle = flow(source=spent, target=available, rate=recycling * spent, publish_total=True)


free = cell.stock(nucleus, "free_mrna_carrier", U)
returning = cell.stock(cytosol, "unloaded_mrna_carrier", U)
carriers = CarrierCycle(resident=resident, primed=primed, available=free, spent=returning, first=actb.mature, second=aldh2.mature)
parts: tuple[Component, ...] = (carriers,)
# Illustrative starting condition with every tracked carrier ready.
start: dict[Stock, Quantity] = {free: 1 * U, returning: 0 * U}

"""A bound fraction of CGGBP1 templates remains available for initiation.

Q92804 RNA binding IDA 587923, stabilization IDA 587916. Human neural
progenitor RNA turnover and immunoprecipitation (PMID 27378374, Fig 5)
support binding and destabilization after TAF15 loss for CGGBP1. Transfer
the direction to this illustrative cell. Assume stabilization acts on
entry into the inactive pool. Keep equal ribosome access on all active
messages so any occupancy effect comes through lifetime.

Assume rapid equilibrium for one effective site per transcript and one
TAF15 unit per site. Use the smaller quadratic root in rationalized form,
with assumed Kd 0.05 U comparable to the 0.1 U transcript and factor
pulses. Recalculate occupancy as active messages decline. Assume half
the usual inactivation hazard on bound templates. No calibrated times.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, function, parameter, reads_amount, reads_flow,
)
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


@function(units_of="total")
def occupied(total: Quantity, message: Quantity) -> Quantity:
    a, b = float(total.value), float(message.value)
    s = a + b + 0.05
    return (2 * a * b / (s + ((a - b) ** 2 + 0.1 * (a + b) + 0.0025) ** 0.5)) * U


message = cell.stock(cytosol, "cggbp1_mrna", U)
inactive = cell.stock(cytosol, "inactive_cggbp1", U)
decay = tr.MessageDecay(message=message, inactive=inactive).named("cggbp1_decay")


class TafProtection(Component):
    source = "PMID 27378374. Equilibrium binding on a closed cytosolic TAF15 pool."
    total: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactivation: Flow = reads_flow(U / T)
    protection = parameter(0.5, within=(0, 1))
    slow = control(
        target=inactivation,
        replace=decay.shortening * (message - protection * occupied.of(total, message)),
    )


taf15 = cell.stock(cytosol, "total_taf15", U)
engaged = cell.stock(cytosol, "cggbp1_ribosomes", U)
protein = cell.stock(cytosol, "new_cggbp1", U)
protection = TafProtection(total=taf15, message=message, inactivation=decay.inactivate)
translation = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=protein,
).named("translate_cggbp1")
parts: tuple[Component, ...] = (protection, decay, translation)
start: dict[Stock, Quantity] = {
    taf15: 0.1 * U, message: 0.1 * U, inactive: 0 * U, engaged: 0 * U, protein: 0 * U,
}

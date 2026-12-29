"""An optional repolarizing Kv11.1 tail redistributes the pump's potassium.

Q12809 RHEA:29463, PMID 7604285 and doi:10.1152/physrev.00036.2011.
Represent a surface tetramer cohort already activated but inactivated.
On repolarization recovery to conduction precedes slower closure.
Resolve only the tail interval. New delivery would enter the closed
pool outside this interval. No inference of voltage or cardiac timing.

At equal total potassium compare a closed pulse with the same amount
initially inactivated. The Na/K pump sees changing external potassium.
Forward and reverse fluxes are gross movements with a fixed electrical
bias favoring entry twofold, assuming equal effective volumes as in
l10_nak. Outward net movement requires more than twice as much inside.
Both fluxes conserve potassium. Only closed tetramers retire.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailCurrent(Component):
    source = (
        "Q12809. Assume 0.25 T recovery and 2 T closing to separate "
        "the timescales. Borrow Kv1.4 permeability at fixed bias."
    )
    inactive: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    recovery = parameter(4 / T, nonnegative=True)
    closing = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    bias = parameter(2, nonnegative=True)
    recover = flow(source=inactive, target=opened, rate=recovery * inactive)
    deactivate = flow(source=opened, target=closed, rate=closing * opened)
    outward = flow(source=inside, target=outside, rate=permeability * opened * inside, publish_total=True)
    inward = flow(source=outside, target=inside, rate=bias * permeability * opened * outside, publish_total=True)


inactive, opened, closed = (
    cell.stock(cytosol, "surface_kcnh2_" + state, U) for state in ("inactivated", "open", "closed")
)
parts: tuple[Component, ...] = (
    synthesis(closed, 0 * U / T, source="Preassembled pulse without ongoing surface delivery."),
    degradation(closed, 0.05 / T, source="Assume 20 T closed surface lifetime."),
    TailCurrent(inactive=inactive, opened=opened, closed=closed, inside=potassium_in, outside=potassium_out),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (inactive, opened, closed)}

"""Q9H252 RHEA:29463. PMID 15705650, rat erg2 in CHO cells:
2 to 10 mM external K increased conductance around three- to fourfold
and slowed recovery and deactivation. Borrow directions only for human
Kv11.2 under a repolarizing bias. No mapping of amount to mM or time
to seconds. No inference about secretory output.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PotassiumTail(Component):
    source = (
        "Borrow Kv11.1 gating scales and fixed twofold inward bias. "
        "Assume saturable K modulation with 1 U half-scale, up to "
        "twofold longer waits and fourfold effective permeability. "
        "Same modifier in both directions preserves the reversal ratio."
    )
    inactive: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    recovery = parameter(4 / T, nonnegative=True)
    closing = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    bias = parameter(2, nonnegative=True)
    _fraction = outside / (half + outside)
    _conductance = permeability * opened * (1 + 3 * _fraction)
    recover = flow(source=inactive, target=opened, rate=recovery * inactive / (1 + _fraction))
    close = flow(source=opened, target=closed, rate=closing * opened / (1 + _fraction))
    outward = flow(source=inside, target=outside, rate=_conductance * inside, publish_total=True)
    inward = flow(source=outside, target=inside, rate=bias * _conductance * outside, publish_total=True)


inactive, opened, closed = (
    cell.stock(cytosol, "surface_kcnh6_" + state, U) for state in ("inactive", "open", "closed")
)
reaction = PotassiumTail(inactive=inactive, opened=opened, closed=closed,
                         inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(closed, 0 * U / T, source="Optional preassembled channel pulse."),
    degradation(closed, 0.05 / T, source="Borrow Kv11.1 closed lifetime."),
)
# Potassium stays in the two shared pools. Na/K pump sees external changes.
start: dict[Stock, Quantity] = {s: 0 * U for s in (inactive, opened, closed)}

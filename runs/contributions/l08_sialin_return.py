"""MAR07196 RHEA:28990. Complement l05_slc17a5 outward transport.

Compare CMAS activation and ATP-dependent acid recovery with
increasing displaced proton equivalents at equal NANS supply.
Each reverse transit restores one luminal proton and transfers
one Neu5Ac to lysosome. Count cytosolic, lysosomal, activated
and NPL-cleaved sugar equivalents separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_slc17a5 import carrier, neu5ac, lumen, displaced, acid


class SialinReturn(Component):
    source = (
        "Q9NRA2 human sialin electroneutral 1:1 symport. Assume "
        "microscopic reversibility as in Human-GEM at equal accessible "
        "volumes. Match dilute 0.5/(U² T) outward coefficient, "
        "using only displaced proton units. This sensitivity case "
        "does not imply net import with an acidic lysosome."
    )
    active: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    entry = cycle(rate=activity * active * cyt * outside,
                  per_cycle=[move(1, cyt, local), move(1, outside, inside)], publish_extent=True)


parts: tuple[Component, ...] = (
    SialinReturn(active=carrier, cyt=neu5ac, local=lumen, outside=displaced, inside=acid),
)
start: dict[Stock, Quantity] = {}

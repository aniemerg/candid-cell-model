"""KCNT1 Q5JUK3 RHEA:29463. Compare matched tetramer pulses
of Slack and Slick under identical brief outward K drive. More K
outside feeds the shared Na/K pump. Gating leaves sodium unchanged,
and each K lost from the cytosol reaches the pump bath.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_nak import sodium_in, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlackChannel(Component):
    source = (
        "Borrow Slack cytosolic sodium EC50 41 mM in expressed-channel "
        "patches (PMC6740956 Fig. 5E), rounding Hill slope 2.4 to 2. "
        "Use l11_kcnt2 10 mM/U local scale and assumed K permeability. "
        "Assume slower relaxation (1 T midpoint), fixed voltage and "
        "no mixed channels or protein replacement during this pulse."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    midpoint = parameter(4.1 * U, within=(0.001, 1000))
    closure = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    _ratio = sodium / midpoint
    gate = flow(source=closed, target=opened, rate=closure * closed * _ratio * _ratio)
    relax = flow(source=opened, target=closed, rate=closure * opened)
    release = flow(source=inside, target=outside, rate=permeability * opened * inside,
                   publish_total=True)


closed = cell.stock(cytosol, "closed_kcnt1_tetramers", U)
opened = cell.stock(cytosol, "open_kcnt1_tetramers", U)
channel = SlackChannel(closed=closed, opened=opened, sodium=sodium_in,
                       inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (channel,)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U}

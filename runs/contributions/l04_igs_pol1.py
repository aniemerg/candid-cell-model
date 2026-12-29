"""R-HSA-427366, upstream Pol I promoter inferred from mouse.
Compare added spacer promoter weight at matched RRN3, T0 and
free Pol I for 47S output and NoRC engagement via DHX9. Model
a separate set of promoter slots. Reserve one RRN3 and Pol I
until escape, returning one Pol I after each spacer transcript.
Ignore interference across the main promoter and buffer NTPs as
in l07_sl1. Assume rapid release without explicit termination.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_rrn3 as recruitment, l04_igs_prna as processing
from runs.nuclear_inventory import cell, nucleus


class SpacerCompletion(Component):
    source = (
        "R-HSA-427366 suggests roughly 2 kb to the main promoter. "
        "Assume 1 T effective residence including termination, half "
        "the 47S duration, without linear length scaling."
    )
    moving: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    finish = cycle(rate=turnover * moving,
                   per_cycle=[move(1, moving, polymerase), form(1, precursor)], publish_extent=True)


ready, bound, moving = (
    cell.stock(nucleus, name, U) for name in ("igs_sl1_ready", "igs_rrn3_pol1", "igs_moving_pol1")
)
parts: tuple[Component, ...] = (
    recruitment.Rrn3Dock(ready=ready, opened=recruitment.pol.ac.opened, closed=recruitment.pol.ac.closed,
                         pair=recruitment.pair, bound=bound, moving=moving,
                         factor=recruitment.free).named("igs_pol1_dock"),
    SpacerCompletion(moving=moving, polymerase=recruitment.pol.pol1_free, precursor=processing.precursor),
)
start: dict[Stock, Quantity] = {ready: 0 * U, bound: 0 * U, moving: 0 * U}

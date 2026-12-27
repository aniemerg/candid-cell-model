"""Chapter 14's variation, which the edition gives in prose and not as a file.

"If the receiver also moves, define contact by the separation of two positions
in the same frame. A receiver starting at 4 L and moving away at 1 L/T meets
the first cargo at 4 T. With the larger load the separation stays four."
"""

from __future__ import annotations

from cellmodel import (
    Cell,
    Component,
    Subject,
    T,
    balance,
    choice,
    compose,
    event,
    flag,
    law,
    nothing,
    parameter,
    published,
    quantity,
    role,
    run,
    variable,
)
from examples.ch14_motion.transport import L, force


class Pursuit(Component):
    source = "The edition's transport with a receiver that moves. All values are invented."

    cargo: Subject = role("moving object")
    receiver: Subject = role("moving receiver")

    position = quantity(on=cargo, unit=L)
    receiver_position = quantity(on=receiver, unit=L)
    moving = flag(on=cargo)
    holder = published(choice(on=cargo, one_of=(nothing, receiver)))

    drag = parameter(2 * force * T / L)
    load = parameter(1 * force)
    drive = parameter(5 * force)
    retreat = parameter(1 * L / T)

    velocity = variable(L / T)

    force_balance = balance(drive - load - drag * velocity, during=moving)
    travel = law(of=position, rate=velocity, until=position >= receiver_position)
    recede = law(of=receiver_position, rate=retreat)
    contact = event(
        when=moving & (position >= receiver_position),  # the separation first reaches zero
        sets=[holder.to(receiver), moving.to(False)],
    )


cell = Cell("track", source="One axis in a common cell frame.")
cargo = cell.subject("cargo", "moving object")
receiver = cell.subject("receiver", "moving receiver")

pursuit = Pursuit(cargo=cargo, receiver=receiver)

light_load = run(
    compose(cell, pursuit),
    label="load 1, receiver moving away",
    until=6 * T,
    start={
        pursuit.position: 0 * L,
        pursuit.receiver_position: 4 * L,
        pursuit.moving: True,
        pursuit.holder: nothing,
    },
)
heavy_load = light_load.with_parameters(
    {pursuit.load: 3 * force}, label="load 3, receiver moving away"
)

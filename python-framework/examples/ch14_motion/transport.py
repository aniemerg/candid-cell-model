"""A schematic mechanical contribution. It makes no quantitative claim about any motor."""

from cellmodel import (
    Component,
    Subject,
    T,
    balance,
    choice,
    event,
    flag,
    law,
    nothing,
    parameter,
    published,
    quantity,
    role,
    unit,
    variable,
)

L = unit("L")  # an abstract length
force = unit("force")  # an abstract force


class Transport(Component):
    source = "The moving object, force scale, friction and capture rule are invented."

    cargo: Subject = role("moving object")
    receiver: Subject = role("waiting receiver")

    position = quantity(on=cargo, unit=L)  # x on a fixed track
    moving = flag(on=cargo)
    holder = published(choice(on=cargo, one_of=(nothing, receiver)))

    drag = parameter(2 * force * T / L)
    load = parameter(1 * force)  # the opposing load, an input the run may change
    drive = parameter(5 * force)  # while moving

    velocity = variable(L / T)

    force_balance = balance(drive - load - drag * velocity, during=moving)  # equals zero
    travel = law(of=position, rate=velocity, until=position >= 4 * L)
    arrival = event(
        when=moving & (position >= 4 * L),  # x first reaches 4 L
        sets=[holder.to(receiver), moving.to(False)],  # transfer the object and end motion
    )

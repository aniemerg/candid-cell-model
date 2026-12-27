"""An entire model as relationships. Chapter 13's pump, responding continuously."""

from cellmodel import (
    Component,
    amol,
    balance,
    compose,
    derive,
    law,
    parameter,
    run,
    s,
    variable,
)


class Pump(Component):
    source = "The pump chapter's ion and fuel questions. All constants are illustrative."

    # The unknowns are trajectories. Each starts at the value given.
    A = variable(amol, start=8)  # ATP
    N = variable(amol, start=30)  # sodium inside
    K = variable(amol, start=60)  # potassium inside
    X = variable(amol, start=0)  # accumulated pump cycles
    Y = variable(amol, start=0)  # returned sodium

    capacity = parameter(6 * amol / s)
    half = parameter(4 * amol)
    back = parameter(2 * amol / s)

    cycles = law(of=X, rate=capacity * A / (half + A))  # dX/dt = 6 A/(4 + A)
    returned = law(of=Y, rate=back)  # dY/dt = 2

    fuel = balance(A + X, 8 * amol)
    sodium = balance(N + 3 * X - Y, 30 * amol)
    potassium = balance(K - 2 * X, 60 * amol)

    outside_sodium = derive(100 * amol - N)
    outside_potassium = derive(100 * amol - K)


pump = Pump()

two_seconds = run(compose(pump), label="pump as relations", until=2 * s)

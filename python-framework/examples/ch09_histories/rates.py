"""Probability over configurations. The submitted equation example chose continuous rates."""

from cellmodel import (
    Cell,
    Component,
    T,
    Variable,
    compose,
    each,
    law,
    parameter,
    reads_variable,
    run,
)


class Capture(Component):
    source = "A submitted equation example. Rates are in numerical teaching time."

    undelivered: Variable = reads_variable()  # x
    free_place: Variable = reads_variable()  # y, delivered with a free place
    captured: Variable = reads_variable()  # z

    load = parameter(1)  # n receptors
    rate = parameter(1 / T)  # the unit rate the equations leave unwritten

    x = law(of=undelivered, rate=-rate * undelivered)
    y = law(of=free_place, rate=rate * undelivered - load * rate * free_place)
    z = law(of=captured, rate=load * rate * free_place)


weights = Cell("weights", source="Mutually exclusive configurations of one vesicle and one place.")
x = weights.variable("x", start=1, low=0, high=1)
y = weights.variable("y", start=0, low=0, high=1)
z = weights.variable("z", start=0, low=0, high=1)

capture = Capture(undelivered=x, free_place=y, captured=z)

one_receptor = run(compose(weights, capture), label="load 1", until=1 * T)
two_receptors = one_receptor.with_parameters({capture.load: 2 * each}, label="load 2")

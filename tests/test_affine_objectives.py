"""An objective must be affine in the choices still open at each evaluation."""

import pytest

from cellmodel import (
    Cell,
    Component,
    Known,
    Quantity,
    Unresolved,
    compose,
    each,
    function,
    least,
    most,
    objective,
    parameter,
    reads_amount,
    reads_variable,
    run,
    total,
    variable,
)
from cellmodel.expr import is_affine_in
from cellmodel.units import time_unit


@pytest.mark.parametrize("tilt", [0, 1])
def test_a_cubic_that_agrees_with_a_line_at_every_probe_is_rejected(tilt: int) -> None:
    class Curve(Component):
        x = variable(low=0, high=3)
        aim = objective(most(x * (x - 1) * (x - 2) - tilt * x))

    box = Curve()
    plan = run(compose(box), label="cubic", until=1 * time_unit("h"))
    # At 0, 1 and 2 this looks constant or decreasing. At 3 it beats the value at 0.
    assert isinstance(plan.solve(box.x), Unresolved)
    assert isinstance(plan.execute().value(box.x), Unresolved)


def test_fixed_factors_and_repeated_ports_in_a_sum_are_affine() -> None:
    class Box(Component):
        x = variable(low=0, high=3)

    class Choose(Component):
        a = reads_variable()
        b = reads_variable()
        weight = reads_amount(each)
        scale = parameter(2)
        aim = objective(most(total(a * weight, weight * b, (a - 1) / scale)))

    inputs = Cell("inputs")
    weight = inputs.stock(inputs.subject("item", "item"), "weight", each)
    box = Box()
    choice = Choose(a=box.x, b=box.x, weight=weight)
    plan = run(compose(inputs, box, choice), label="sum", start={weight: 2 * each})
    assert plan.solve(box.x) == Known(3 * each)


def test_a_fixed_input_makes_a_product_linear_only_for_that_query() -> None:
    class Pair(Component):
        x = variable(low=0, high=3)
        y = variable(low=0, high=3)
        aim = objective(most(x * y))

    pair = Pair()
    plan = run(compose(pair), label="product")
    assert plan.solve(pair.x, given={pair.y: 2 * each}) == Known(3 * each)
    assert isinstance(plan.solve(pair.x), Unresolved)


def test_nonlinear_tie_policy_is_detected_after_wiring() -> None:
    class Box(Component):
        x = variable(low=0, high=3)

    class Choose(Component):
        a = reads_variable()
        b = reads_variable()
        aim = objective(most(a - b), least(a * b))

    box = Box()
    choice = Choose(a=box.x, b=box.x)
    plan = run(compose(box, choice), label="tie")
    assert isinstance(plan.solve(box.x), Unresolved)


def test_denominators_and_opaque_calls_must_be_fixed() -> None:
    @function(units_of="amount")
    def opaque(amount: Quantity) -> Quantity:
        raise AssertionError("A structural check must never evaluate the function.")

    class Terms(Component):
        x = variable(low=1, high=3)
        y = variable(low=1, high=3)
        aim = objective(most(y / x), least(opaque.of(x) * y))

    box = Terms()
    for aim in box.describe().objectives[0].aims:
        assert not is_affine_in(aim, {box.x.key, box.y.key})
        assert is_affine_in(aim, {box.y.key})

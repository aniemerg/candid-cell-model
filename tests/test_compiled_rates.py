"""A compiled rate must have a determined value and the declared units."""

from __future__ import annotations

from fractions import Fraction

import pytest

pytest.importorskip("scipy")

from cellmodel import (
    Approximate,
    Bounded,
    Cell,
    Component,
    Quantity,
    Stock,
    T,
    U,
    Unknown,
    balance,
    compose,
    flow,
    function,
    most,
    objective,
    reads_amount,
    run,
    variable,
)
from cellmodel.kinetics import Kinetics, integrate
from cellmodel.units import UnitError


class Tied(Component):
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    x = variable(U / T, low=1, high=2)
    y = variable(U / T, low=1, high=2)
    fixed = balance(x + y, 3 * U / T)
    move = flow(source=a, target=b, rate=x)


def inventory() -> tuple[Cell, Stock, Stock]:
    cell = Cell("inventory")
    place = cell.subject("p", "p")
    return cell, cell.stock(place, "a", U), cell.stock(place, "b", U)


@pytest.mark.parametrize("horizon", [0, 1])
def test_unresolved_choice_preserves_amounts_and_range_but_has_no_rate(horizon: int) -> None:
    cell, a, b = inventory()
    pair = Tied(a=a, b=b)
    plan = run(compose(cell, pair), label="tie", until=1 * T, start={a: 10 * U, b: 0 * U})
    result = Kinetics(plan).integrate(until=horizon * T, choose_every=1 * T)
    assert isinstance(result.rate(pair.move, at=0 * T), Unknown)
    assert [item.code for item in result.findings] == ["undecided-rate"]
    assert result.value(pair.x, at=0 * T) == Bounded(1 * U / T, 2 * U / T)
    opening = result.value(a, at=0 * T)
    assert isinstance(opening, Approximate) and opening.value == 10 * U


def test_determined_rate_is_evaluated_even_for_a_zero_duration() -> None:
    class Chosen(Component):
        a: Stock = reads_amount(U)
        b: Stock = reads_amount(U)
        x = variable(U / T, low=1, high=2)
        priority = objective(most(x))
        move = flow(source=a, target=b, rate=x)

    cell, a, b = inventory()
    pair = Chosen(a=a, b=b)
    plan = run(compose(cell, pair), label="chosen", until=1 * T, start={a: 10 * U, b: 0 * U})
    result = Kinetics(plan).integrate(until=0 * T, choose_every=1 * T)
    answer = result.rate(pair.move)
    assert isinstance(answer, Approximate) and float(answer.value.value) == pytest.approx(2)


def test_failed_next_choice_does_not_reuse_the_previous_rate() -> None:
    class Limited(Component):
        a: Stock = reads_amount(U)
        b: Stock = reads_amount(U)
        x = variable(U / T, low=1, high=4)
        fixed = balance(x, a * (1 / T))
        move = flow(source=a, target=b, rate=x)

    cell, a, b = inventory()
    pair = Limited(a=a, b=b)
    plan = run(compose(cell, pair), label="second choice", until=1 * T, start={a: 3 * U, b: 0 * U})
    boundary = Fraction(3, 4) * T
    result = integrate(plan, choose_every=boundary)
    first = result.rate(pair.move, at=0 * T)
    assert isinstance(first, Approximate) and first.value == 3 * U / T
    assert [item.code for item in result.findings] == ["conflicting-balances"]
    assert isinstance(result.value(a, at=boundary), Approximate)
    assert isinstance(result.rate(pair.move, at=boundary), Unknown)


@function(units_of="x")
def wrong(x: Quantity) -> Quantity:
    return 1 * T


@function(units_of="x")
def wrong_nearby(x: Quantity) -> Quantity:
    return x if x.value == 10 else 1 * T


@pytest.mark.parametrize("slope_only", [False, True])
def test_compiled_function_must_preserve_the_declared_unit(slope_only: bool) -> None:
    class Invalid(Component):
        a: Stock = reads_amount(U)
        b: Stock = reads_amount(U)
        move = flow(source=a, target=b, rate=(wrong_nearby if slope_only else wrong).of(a) * (1 / T))

    cell, a, b = inventory()
    pair = Invalid(a=a, b=b)
    plan = run(compose(cell, pair), label="wrong units", until=1 * T, start={a: 10 * U, b: 0 * U})
    with pytest.raises(UnitError, match="must return an amount in U"):
        if slope_only:
            import numpy

            compiled = Kinetics(plan)
            compiled.jacobian(0.0, numpy.array(compiled.start))
        else:
            integrate(plan)

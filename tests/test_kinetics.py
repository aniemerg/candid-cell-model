"""The floating-point core for plain kinetics, against closed forms and against the exact engine."""

from __future__ import annotations

import math
from fractions import Fraction

import pytest

pytest.importorskip("scipy", reason="The floating-point core needs the `stiff` dependency group.")

from cellmodel import (  # noqa: E402
    Approximate,
    Cell,
    Component,
    Known,
    Quantity,
    Stock,
    T,
    U,
    Unknown,
    accurate,
    compose,
    cycle,
    event,
    external,
    flag,
    flow,
    form,
    function,
    parameter,
    published,
    reads_amount,
    role,
    run,
    spend,
    when,
)
from cellmodel.expr import Subject  # noqa: E402
from cellmodel.kinetics import METHODS, Kinetics, NotKinetics, integrate  # noqa: E402
from cellmodel.model import Run  # noqa: E402
from examples.ch13_physics import run as physics  # noqa: E402


def number(answer: object) -> float:
    assert isinstance(answer, (Approximate, Known)), answer
    assert isinstance(answer.value, Quantity)
    return float(answer.value.value)


class Chain(Component):
    """a -> b -> c, the first step a hundred thousand times faster than the second."""

    source = "Invented."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    fast = parameter(10_000 / T)
    slow = parameter(Fraction(1, 10) / T)
    first = flow(source=a, target=b, rate=fast * a)
    second = cycle(rate=slow * b, per_cycle=[spend(1, b), form(2, c)])


def chain(until: Quantity = 30 * T) -> tuple[Run, Chain, dict[str, Stock]]:
    cell = Cell("cell")
    place = cell.subject("p", "p")
    stocks = {name: cell.stock(place, name, U) for name in ("a", "b", "c", "idle")}
    made = Chain(**stocks)
    start = {stocks["a"]: 3 * U, stocks["b"]: 0 * U, stocks["c"]: 0 * U, stocks["idle"]: 7 * U}
    return run(compose(cell, made), label="chain", until=until, start=start), made, stocks


def closed_form(t: float) -> tuple[float, float, float]:
    fast, slow = 10_000.0, 0.1
    a = 3 * math.exp(-fast * t)
    b = 3 * fast / (fast - slow) * (math.exp(-slow * t) - math.exp(-fast * t))
    return a, b, 2 * (3 - a - b)


@pytest.mark.parametrize(("method", "within"), [("Radau", 2e-9), ("BDF", 5e-8), ("LSODA", 5e-8)])
def test_a_stiff_chain_matches_its_closed_form(method: str, within: float) -> None:
    """The tolerance of 1e-9 bounds each step. Over the run the multistep methods drift further than Radau."""
    one, _, stocks = chain()
    found = integrate(one, method=method)
    assert found.status == "settled"
    for at in (Fraction(1, 10_000), Fraction(1), Fraction(30)):
        a, b, c = closed_form(float(at))
        assert number(found.value(stocks["b"], at=at * T)) == pytest.approx(b, rel=within)
        assert number(found.value(stocks["c"], at=at * T)) == pytest.approx(c, rel=within, abs=1e-11)
        assert number(found.value(stocks["a"], at=at * T)) == pytest.approx(a, rel=within, abs=3e-12)


def test_every_changing_amount_is_approximate_and_names_the_method() -> None:
    one, made, stocks = chain()
    found = integrate(one)
    answer = found.value(stocks["b"])
    assert isinstance(answer, Approximate)
    assert "stiff numerical integration (Radau) in floating point" in answer.method
    assert "relative tolerance of 1e-09" in answer.method
    rate = found.rate(made.second)
    assert isinstance(rate, Approximate)
    assert number(rate) == pytest.approx(0.1 * closed_form(30.0)[1], rel=2e-9)


def test_an_amount_nothing_changes_is_known_exactly() -> None:
    one, _, stocks = chain()
    assert integrate(one).value(stocks["idle"]) == Known(7 * U)


def test_an_amount_too_small_to_tell_from_none_is_none() -> None:
    """After 30 T the first stock holds 3 e^-300000 U. No solver can tell that from empty, or its sign."""
    one, _, stocks = chain()
    for method in METHODS:
        assert number(integrate(one, method=method).value(stocks["a"])) == 0.0


def test_the_tolerance_asked_for_is_the_tolerance_used() -> None:
    one, _, stocks = chain()
    loose = integrate(one.solved_by(accurate(tolerance=Fraction(1, 1000))))
    assert "relative tolerance of 0.001" in loose.value(stocks["b"]).method  # type: ignore[union-attr]
    assert loose.steps < integrate(one).steps


def test_the_core_agrees_with_the_engine_on_a_run_of_the_edition() -> None:
    """Chapter 13's pump, responding continuously for two seconds. Both read the same description."""
    one = physics.two_seconds
    exact, found = one.execute(), integrate(one)
    assert exact.status == found.status == "settled"
    compared = 0
    for key in found.index:
        theirs = exact.value(key)
        assert isinstance(theirs, (Known, Approximate))
        assert number(found.value(key)) == pytest.approx(number(theirs), rel=1e-7, abs=1e-9)
        compared += 1
    assert compared >= 8


class Steady(Component):
    source = "Invented."
    x: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    drain = flow(source=x, target=y, rate=2 * U / T)


def test_an_emptied_stock_is_reported_and_left_to_the_engine() -> None:
    """A constant drain empties 3 U at 1.5 T. What follows is decided at that instant, by the engine."""
    cell = Cell("cell")
    place = cell.subject("p", "p")
    x, y = cell.stock(place, "x", U), cell.stock(place, "y", U)
    one = run(compose(cell, Steady(x=x, y=y)), label="steady", until=4 * T, start={x: 3 * U, y: 0 * U})
    found = integrate(one)
    assert found.status == "open"
    assert [f.code for f in found.findings] == ["overdrawn-stock"]
    assert "run.execute()" in found.findings[0].needed
    assert number(found.value(x, at=1 * T)) == pytest.approx(1.0, rel=1e-8)
    assert found.findings[0].at is not None
    assert float(found.findings[0].at.value) == pytest.approx(1.5, rel=1e-9)
    assert isinstance(found.value(x), Unknown), "nothing is reported after the stock has gone below zero"
    assert [f.code for f in one.execute().findings] == ["overdrawn-stock"]


class Switched(Component):
    source = "Invented."
    thing: Subject = role("thing")
    x: Stock = reads_amount(U)
    full = published(flag(on=thing))
    drain = flow(source=x, target=external("sink"), rate=when(x > 1 * U, 2 * U / T))
    fill = event(when=x >= 5 * U, sets=[full.to(True)])


def test_a_description_that_needs_a_decision_is_refused_with_its_reasons() -> None:
    cell = Cell("cell")
    place = cell.subject("p", "p")
    x = cell.stock(place, "x", U)
    made = Switched(thing=place, x=x)
    one = run(compose(cell, made), label="switched", until=2 * T, start={x: 3 * U, made.full: False})
    with pytest.raises(NotKinetics) as refusal:
        Kinetics(one)
    text = str(refusal.value)
    assert "It has events: switched.fill." in text
    assert "It has rates switched by a condition: switched.drain." in text
    assert "It still runs on the engine: run.execute()." in text
    assert one.execute().status == "settled"


@function(units_of="base")
def squared(base: Quantity, scale: Quantity) -> Quantity:
    return Quantity(base.value * base.value / scale.value, base.unit)


class Curved(Component):
    source = "Invented."
    x: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    grow = flow(source=x, target=y, rate=squared.of(x, 4 * U) * (Fraction(1, 2) / T))


def test_an_authors_function_is_called_as_it_was_declared() -> None:
    """dx/dt = -x^2 / 8, so x = 8 / (t + 4) from x = 2."""
    cell = Cell("cell")
    place = cell.subject("p", "p")
    x, y = cell.stock(place, "x", U), cell.stock(place, "y", U)
    one = run(compose(cell, Curved(x=x, y=y)), label="curved", until=12 * T, start={x: 2 * U, y: 0 * U})
    found = integrate(one, method="Radau")
    assert number(found.value(x)) == pytest.approx(0.5, rel=1e-8)
    assert number(found.value(y, at=4 * T)) == pytest.approx(1.0, rel=1e-8)
    assert number(found.value(x)) == pytest.approx(number(one.execute().value(x)), rel=1e-7)


def test_the_written_out_jacobian_is_the_slope_of_the_rates() -> None:
    """Each entry against a difference of the compiled rates, for products, quotients and an author's function."""
    import numpy

    cell = Cell("cell")
    place = cell.subject("p", "p")
    stocks = {name: cell.stock(place, name, U) for name in ("a", "b", "c", "idle")}

    class Mixed(Component):
        source = "Invented."
        a: Stock = reads_amount(U)
        b: Stock = reads_amount(U)
        c: Stock = reads_amount(U)
        idle: Stock = reads_amount(U)
        k = parameter(Fraction(3, 2) / T)
        half = parameter(2 * U)
        bind = cycle(rate=k * a * (b / (half + b)) - k * c * (idle / (7 * U)), per_cycle=[spend(1, a), spend(2, b), form(1, c)])
        curve = flow(source=c, target=a, rate=squared.of(c, 4 * U) * (Fraction(1, 2) / T))

    start = {stocks["a"]: 3 * U, stocks["b"]: Fraction(5, 2) * U, stocks["c"]: Fraction(7, 10) * U, stocks["idle"]: 7 * U}
    compiled = Kinetics(run(compose(cell, Mixed(**stocks)), label="mixed", until=1 * T, start=start))
    y = numpy.array(compiled.start)
    written = compiled.jacobian(0.0, y).toarray()
    for column in range(len(y)):
        step = 1e-6 * y[column]
        up, down = y.copy(), y.copy()
        up[column] += step
        down[column] -= step
        measured = (numpy.array(compiled.slope(0.0, up)) - numpy.array(compiled.slope(0.0, down))) / (2 * step)
        assert written[:, column] == pytest.approx(measured, rel=1e-6, abs=1e-9)
    assert numpy.count_nonzero(written) == 9, "every amount responds to every amount here"


# ----- rates that an objective chooses, found on a window and held ---------------------------------


def test_rates_chosen_on_a_window_approach_the_engine() -> None:
    """The engine chooses at every evaluation. Holding a choice for a window is a method, and its error

    falls in step with the window.
    """
    from tests.test_objectives import culture, h

    one, m, sugar, acid, mass = culture(20, Fraction(1, 2))
    exact = one.execute()
    compiled = Kinetics(one)
    assert compiled.read == ["metabolism.ferment", "metabolism.growth", "metabolism.split"]
    errors = []
    for per_hour in (10, 100):
        found = compiled.integrate(choose_every=Fraction(1, per_hour) * h)
        assert found.status == "settled"
        assert found.choices == per_hour // 2
        errors.append(
            max(
                abs(number(found.value(what)) - number(exact.value(what))) / number(exact.value(what))
                for what in (sugar, mass, acid)
            )
        )
    assert errors[0] < 1e-4 and errors[1] < 1e-5
    assert 5 < errors[0] / errors[1] < 20, "a tenth of the window, about a tenth of the error"
    answer = found.value(mass)
    assert isinstance(answer, Approximate)
    assert answer.method.endswith("with the chosen rates found by HiGHS every 1/100 h and held between")
    assert number(found.value(m.growth)) == pytest.approx(number(exact.value(m.growth)), rel=1e-5)


def test_how_often_rates_are_chosen_has_to_be_stated() -> None:
    from tests.test_objectives import culture

    one, _, _, _, _ = culture(20, Fraction(1, 2))
    with pytest.raises(ValueError, match="Say how often it is chosen: choose_every="):
        integrate(one)


def test_the_float_core_also_keeps_a_range_and_chooses_nothing() -> None:
    """A flow reads a carrier's rate, and the objective leaves that rate between two values."""
    from cellmodel import Bounded
    from tests.test_objectives import Fastest, h, worn_culture

    one, m, _, _ = worn_culture(Fastest)
    found = integrate(one, choose_every=Fraction(1, 100) * h)
    assert found.status == "open"
    (finding,) = found.findings
    assert finding.code == "undecided-rate"
    assert finding.where == ("metabolism.carrier_a",)
    assert "leave it between 2.47619 and 8" in finding.because
    answer = found.value(m.carrier_a, at=0 * h)
    assert isinstance(answer, Bounded)
    # The exact ends are 52/21 and 8. A later question may give up a billionth of the best growth,
    # which a float cannot hold exactly, and that widens the range by a few parts in a hundred million.
    assert float(answer.low.value) == pytest.approx(52 / 21, rel=1e-6)
    assert float(answer.high.value) == pytest.approx(8, rel=1e-6)


def test_a_sum_of_thousands_of_terms_can_be_written() -> None:
    """One metabolite of a published network can take part in thousands of reactions."""
    from cellmodel import balance, most, objective, total, unit, variable
    from cellmodel.units import time_unit

    rate = unit("mmol") / time_unit("h")
    attributes: dict[str, object] = {"source": "Invented.", "__annotations__": {}}
    routes = [variable(rate, low=0, high=3) for _ in range(5000)]
    for number, route in enumerate(routes):
        attributes[f"route_{number}"] = route
    taken = attributes["taken"] = variable(rate, low=0, high=7)
    attributes["shared"] = balance(total(*routes), taken)
    attributes["aim"] = objective(most(taken))
    wide = type("Wide", (Component,), attributes)()
    one = run(compose(wide), label="wide", until=1 * time_unit("h"))
    assert "route_4999" in one.model.describe()
    compiled = Kinetics(one)
    assert compiled.range_of("wide.taken", []) == pytest.approx((7, 7), rel=1e-7)
    assert compiled.range_of("wide.route_0", []) == pytest.approx((0, 3), rel=1e-7)


def test_a_choice_is_measured_by_its_smallest_limit_when_nothing_else_sets_a_size() -> None:
    """Published networks write "no limit" as a large number, and every right-hand side is zero."""
    from cellmodel import balance, most, objective, unit, variable
    from cellmodel.units import time_unit

    rate = unit("mmol") / time_unit("h")

    class Network(Component):
        source = "Invented."
        taken = variable(rate, low=0, high=Fraction(1, 1000))
        wasted = variable(rate, low=0, high=1000000)
        grown = variable(rate, low=0, high=1000000)
        carbon = balance(taken, wasted + 2 * grown)
        aim = objective(most(grown))

    one = run(compose(Network()), label="network", until=1 * time_unit("h"))
    ends = Kinetics(one).range_of("network.grown", [])
    assert not isinstance(ends, str)
    least, most_ = ends
    # Measured by the largest limit, the billionth a later question may give up was a millionth here.
    assert most_ == pytest.approx(1 / 2000, rel=1e-9)
    assert least == pytest.approx(1 / 2000, rel=1e-6)


def test_a_culture_that_cannot_meet_its_upkeep_stops_the_float_core_too() -> None:
    from tests.test_objectives import culture, h

    one, _, _, _, mass = culture(Fraction(1, 40), Fraction(1), grams=Fraction(1))
    found = integrate(one, choose_every=Fraction(1, 1000) * h)
    assert found.status == "open"
    (finding,) = found.findings
    assert finding.code == "conflicting-balances"
    assert finding.because == "No rates satisfy the balances and the bounds together."
    assert finding.at is not None and 0 < finding.at.value < Fraction(1, 10)
    assert isinstance(found.value(mass), Unknown)
    assert number(found.value(mass, at=Fraction(1, 100) * h)) > 1.0

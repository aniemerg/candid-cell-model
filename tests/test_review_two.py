"""What a second independent review found, kept as tests.

A second reviewer, who had seen neither the engine's source nor the first
review, ran the engine after the first review's defects were fixed. Each test
here is one of that reviewer's models, with the outcome the reviewer showed to
be right. The components are invented for the tests.
"""

from __future__ import annotations

import time
from fractions import Fraction
from math import asin, exp, log, pi
from typing import Any

import pytest

import cellmodel.engine as engine_module
from cellmodel import (
    Alternatives,
    Approximate,
    Cell,
    Component,
    ExecutionRefused,
    Flow,
    Interrupt,
    Known,
    Quantity,
    Run,
    Saved,
    Stock,
    Subject,
    T,
    U,
    Unknown,
    balance,
    choice,
    compose,
    cycle,
    event,
    external,
    flag,
    flow,
    form,
    function,
    held,
    law,
    nothing,
    parameter,
    priority,
    proportional,
    published,
    quantity,
    reads_amount,
    reads_flow,
    role,
    run,
    share,
    signal,
    spend,
    variable,
    when,
)
from cellmodel.result import Result


def times(answer: object) -> list[float]:
    assert isinstance(answer, (Known, Approximate)), answer
    return [float(q.value) for q in answer.value]


def near(answer: object) -> float:
    """The number in an exact or an approximate answer."""
    assert isinstance(answer, (Known, Approximate)), answer
    assert isinstance(answer.value, Quantity)
    return float(answer.value.value)


def moment(answer: object) -> float | None:
    """The time in an answer to first_time, or None if the answer is that it never held."""
    assert isinstance(answer, (Known, Approximate)), answer
    if answer.value is nothing:
        return None
    assert isinstance(answer.value, Quantity)
    return float(answer.value.value)


def told(answer: object) -> object:
    """What an exact or an approximate answer says."""
    assert isinstance(answer, (Known, Approximate)), answer
    return answer.value


def codes(result: Result) -> list[str]:
    return [finding.code for finding in result.findings]


def happened(result: Result) -> list[list[tuple[float, str]]]:
    return [[(float(o.time), o.event) for o in h.occurrences] for h in result.histories]


# ----- an answer decided by an approximate value is approximate ---------------------------------


class Gated(Component):
    source = "Two flows switched by an integrated amount. Invented."
    thing: Subject = role("thing")
    x: Stock = reads_amount(U)
    v: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    z: Stock = reads_amount(U)
    k = parameter(1 / T)
    on = signal(True, then=[(2 * T, False)])
    dv = flow(source=external("a"), target=v, rate=when(on, 1 * U / T))
    dx = flow(source=external("b"), target=x, rate=when(on, k * v))
    pay = flow(source=external("tap"), target=y, rate=when(x >= 2 * U, 1 * U / T), publish_total=True)
    other = flow(source=external("tap2"), target=z, rate=when(x < 2 * U, 1 * U / T), publish_total=True)


def test_a_flow_switched_by_an_approximate_amount_is_approximate() -> None:
    """x is integrated and comes to rest at 2 U, the threshold of two switches.

    Which side of the threshold it rests on is a matter of rounding. What the
    two flows then deliver is the right number, and is not exact.
    """
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    x, v, y, z = (cell.stock(thing, name, U) for name in "xvyz")
    rig = Gated(thing=thing, x=x, v=v, y=y, z=z)
    start: dict[Any, Any] = {x: 0 * U, v: 0 * U, y: 0 * U, z: 0 * U}
    result = run(compose(cell, rig), label="gate", until=5 * T, start=start).execute()
    assert isinstance(result.value(y), Approximate)
    assert isinstance(result.value(z), Approximate)
    assert near(result.value(y)) == pytest.approx(3, abs=1e-6)
    assert near(result.value(z)) == pytest.approx(2, abs=1e-6)
    assert isinstance(result.rate(rig.pay, 1 * T), Approximate)
    assert isinstance(result.rate(rig.pay, 4 * T), Approximate)


def swinging(threshold: str) -> tuple[Result, Any, Stock]:
    class Swing(Component):
        source = "x = sin t, and a flag set when it passes a threshold. Invented."
        thing: Subject = role("thing")
        x = quantity(on=thing, unit=U, published=True)
        v = quantity(on=thing, unit=U, published=True)
        y: Stock = reads_amount(U)
        k = parameter(1 / T)
        rang = published(flag(on=thing))
        done = published(flag(on=thing))
        go = signal(False, then=[(4 * T, True), (6 * T, False)])
        move = law(of=x, rate=k * v)
        pull = law(of=v, rate=-(k * x))
        ring = event(when=x >= Fraction(threshold) * U, sets=[rang.to(True)])
        confirm = event(when=rang & go, sets=[done.to(True)])
        pay = flow(source=external("tap"), target=y, rate=when(rang & go, 1 * U / T), publish_total=True)

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    y = cell.stock(thing, "y", U)
    swing = Swing(thing=thing, y=y)
    start: dict[Any, Any] = {swing.x: 0 * U, swing.v: 1 * U, y: 0 * U, swing.rang: False, swing.done: False}
    return run(compose(cell, swing), label="swing", until=8 * T, start=start).execute(), swing, y


def test_a_flag_set_at_an_approximate_time_makes_what_it_switches_approximate() -> None:
    """The flag is set where x passes 1/2 U, at a time that was searched for."""
    result, swing, y = swinging("1/2")
    assert times(result.occurrences(swing.ring)) == pytest.approx([asin(0.5)], abs=1e-8)
    assert isinstance(result.occurrences(swing.ring), Approximate)
    assert result.value(swing.rang) == Approximate(True, result.engine.method_text())
    assert near(result.value(y)) == pytest.approx(2, abs=1e-9)
    assert isinstance(result.value(y), Approximate)
    assert isinstance(result.rate(swing.pay, 5 * T), Approximate)
    assert isinstance(result.value(swing.done), Approximate)


def test_an_event_that_does_not_act_because_of_an_approximate_value_is_approximate() -> None:
    """x never quite reaches 1.0000000001 U, so the flag stays unset, approximately."""
    result, swing, y = swinging("1.0000000001")
    assert times(result.occurrences(swing.ring)) == []
    assert isinstance(result.occurrences(swing.ring), Approximate)
    assert isinstance(result.value(swing.rang), Approximate)
    assert isinstance(result.value(y), Approximate)
    assert near(result.value(y)) == 0


# ----- the tolerance means the same whatever the scale and the horizon --------------------------


def chase(scale: str) -> float:
    class Chase(Component):
        source = "An amount that relaxes toward a supply fed from outside. Invented."
        thing: Subject = role("thing")
        s: Stock = reads_amount(U)
        a = quantity(on=thing, unit=U, published=True)
        r = parameter(1 * U / T)
        k = parameter(1 / T)
        feed = flow(source=external("tap"), target=s, rate=r)
        chase = law(of=a, rate=k * (s - a))

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    s = cell.stock(thing, "s", U)
    c = Chase(thing=thing, s=s)
    made = run(
        compose(cell, c),
        label="chase",
        until=5 * T,
        start={s: 0 * U, c.a: 0 * U},
        parameters={c.r: Fraction(scale) * U / T},
    )
    return near(made.execute().value(c.a)) / float(Fraction(scale))


@pytest.mark.parametrize("scale", ["1", "1e-6", "1e-15", "1e-20", "1e12"])
def test_the_tolerance_is_met_whatever_the_size_of_the_amounts(scale: str) -> None:
    """Both amounts start at nothing. Scaling the supply scales the answer, and nothing else."""
    true = 5 - (1 - exp(-5))
    assert chase(scale) == pytest.approx(true, rel=1e-8)


class Decay(Component):
    source = "Plain first-order decay. Invented."
    thing: Subject = role("thing")
    x = quantity(on=thing, unit=U, published=True)
    r = parameter(1 / T)
    fall = law(of=x, rate=-(r * x))


class Logistic(Component):
    source = "Growth to a plateau. Invented."
    thing: Subject = role("thing")
    x = quantity(on=thing, unit=U, published=True)
    r = parameter(1 / T)
    cap = parameter(10 * U)
    grow = law(of=x, rate=r * x * (cap - x) / cap)


def followed(kind: type[Component], horizon: int) -> tuple[Result, Any]:
    cell = Cell("cell")
    made: Any = kind(thing=cell.subject("thing", "thing"))
    result = run(compose(cell, made), label="law", until=horizon * T, start={made.x: 1 * U}).execute()
    return result, made


@pytest.mark.parametrize("horizon", [10, 1000, 20000])
def test_a_value_at_an_early_time_does_not_depend_on_how_long_the_run_is(horizon: int) -> None:
    result, decay = followed(Decay, horizon)
    assert near(result.value(decay.x, 5 * T)) == pytest.approx(exp(-5), rel=1e-8)


def test_a_smooth_law_followed_to_its_plateau_over_a_long_run() -> None:
    """This raised an OverflowError. The first trial step was as long as the run."""
    result, logistic = followed(Logistic, 20000)
    assert result.status == "settled"
    assert near(result.value(logistic.x)) == pytest.approx(10, rel=1e-8)
    assert near(result.value(logistic.x, 5 * T)) == pytest.approx(10 / (1 + 9 * exp(-5)), rel=1e-8)


def test_a_run_too_long_for_the_method_is_an_open_question_about_effort(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The method's steps cannot be longer than a few times the fastest rate allows.

    A run with more of them than the limit ends with a finding that says the
    limit proves nothing about the description. The limit is lowered here so
    that the test is quick.
    """
    monkeypatch.setattr(engine_module, "STEP_LIMIT", 500)
    result, decay = followed(Decay, 20000)
    assert result.status == "open"
    assert codes(result) == ["effort-limit"]
    assert "proves nothing" in result.findings[0].because
    assert isinstance(result.value(decay.x), Unknown)
    assert near(result.value(decay.x, 5 * T)) == pytest.approx(exp(-5), rel=1e-8)


class Chain(Component):
    source = "A fast stage before a slow one. Invented."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    k1 = parameter(1 / T)
    k2 = parameter(1 / T)
    fast = flow(source=a, target=b, rate=k1 * a)
    slow = flow(source=b, target=c, rate=k2 * b)


def chain(k1: int, horizon: int) -> tuple[Result, Stock, Stock, Stock]:
    cell = Cell("cell")
    box = cell.subject("box", "box")
    a, b, c = (cell.stock(box, name, U) for name in "abc")
    made = Chain(a=a, b=b, c=c)
    result = run(
        compose(cell, made),
        label="chain",
        until=horizon * T,
        start={a: 1 * U, b: 0 * U, c: 0 * U},
        parameters={made.k1: Fraction(k1) / T},
    ).execute()
    return result, a, b, c


def test_a_fast_stage_before_a_slow_one_is_followed_without_great_effort() -> None:
    """The fast stage is over in a hundredth of the run. It took 27,000 steps and 19 seconds."""
    began = time.perf_counter()
    result, a, b, c = chain(1000, 10)
    assert time.perf_counter() - began < 5
    assert result.status == "settled"
    true = 1000 / (1 - 1000) * (exp(-1000 * 10) - exp(-10))
    assert near(result.value(b)) == pytest.approx(true, rel=1e-7)
    steps = sum(len(segment.steps) for segment in result.histories[0].branch.segments)
    assert steps < 2000


def test_an_amount_within_the_resolution_of_nothing_is_empty() -> None:
    """The first stock decays for ever. Once it is too small for the run to tell from
    nothing it is nothing, and what left it is all accounted for."""
    result, a, b, c = chain(1000, 10)
    assert near(result.value(a)) == 0
    assert isinstance(result.value(a), Approximate)
    assert near(result.value(a, Fraction(1, 1000) * T)) == pytest.approx(exp(-1), rel=1e-8)
    total = near(result.value(a)) + near(result.value(b)) + near(result.value(c))
    assert total == pytest.approx(1, abs=1e-9)
    assert abs(near(result.unaccounted(a))) < 1e-9


# ----- conditions that are not straight lines in time -------------------------------------------


@function(units_of="level")
def ramp(level: Quantity) -> Quantity:
    return level * 0 if level.value <= 2 else level - 2 * U


def tank_with_balance(kind: str, horizon: int) -> tuple[Result, Any, Stock]:
    class Tank(Component):
        source = "A threshold on a value that a balance computes from a level. Invented."
        thing: Subject = role("thing")
        level: Stock = reads_amount(U)
        out: Stock = reads_amount(U)
        rang = published(flag(on=thing))
        unit = parameter(1 * U)
        v = variable(U)
        fill = flow(source=external("tap"), target=level, rate=1 * U / T)
        rel = balance(v, ramp.of(level)) if kind == "ramp" else balance(v * unit, level * level)
        ring = event(when=v >= 1 * U, sets=[rang.to(True)])
        spill = flow(source=external("x"), target=out, rate=when(v >= 1 * U, 1 * U / T))

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    level = cell.stock(thing, "level", U)
    out = cell.stock(thing, "out", U)
    tank = Tank(thing=thing, level=level, out=out)
    start: dict[Any, Any] = {level: 0 * U, out: 0 * U, tank.rang: False}
    return run(compose(cell, tank), label=kind, until=horizon * T, start=start).execute(), tank, out


@pytest.mark.parametrize(("kind", "at"), [("ramp", 3), ("square", 1)])
@pytest.mark.parametrize("horizon", [6, 10])
def test_a_threshold_on_a_value_that_a_balance_computes_through_a_curve(
    kind: str, at: int, horizon: int
) -> None:
    """v >= 1 U is a straight line in v. v is not a straight line in time.

    The threshold was placed where a straight line from the start would meet
    it, which is the wrong time, and the time was called exact.
    """
    result, tank, out = tank_with_balance(kind, horizon)
    assert result.status == "settled"
    assert times(result.occurrences(tank.ring)) == pytest.approx([at], abs=1e-8)
    assert near(result.value(out)) == pytest.approx(horizon - at, abs=1e-7)
    assert moment(result.first_time(tank.v >= 1 * U)) == pytest.approx(at, abs=1e-8)


class Plateau(Component):
    source = "Conditions that sit on their edge for a while. Invented."
    thing: Subject = role("thing")
    level: Stock = reads_amount(U)
    side: Stock = reads_amount(U)
    rang = published(flag(on=thing))
    waited = published(flag(on=thing))
    fill = flow(source=external("tap"), target=level, rate=1 * U / T)
    drip = flow(source=external("tap2"), target=side, rate=when(ramp.of(level) <= 0 * U, 1 * U / T))
    ring = event(when=ramp.of(level) > 0 * U, sets=[rang.to(True)])
    wait = event(after=held(ramp.of(level) <= 0 * U, 3 * T), sets=[waited.to(True)])


@pytest.mark.parametrize("horizon", [6, 10])
def test_a_condition_that_starts_on_its_edge_is_found_when_it_leaves(horizon: int) -> None:
    """ramp(level) is exactly zero until 2 T. A search for a change of sign saw none."""
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    level = cell.stock(thing, "level", U)
    side = cell.stock(thing, "side", U)
    tank = Plateau(thing=thing, level=level, side=side)
    start: dict[Any, Any] = {level: 0 * U, side: 0 * U, tank.rang: False, tank.waited: False}
    made = run(compose(cell, tank), label="plateau", until=horizon * T, start=start, waits_start_at_zero=True)
    result = made.execute()
    assert result.status == "settled"
    assert times(result.occurrences(tank.ring)) == pytest.approx([2], abs=1e-6)
    assert near(result.value(side)) == pytest.approx(2, abs=1e-6)
    assert times(result.occurrences(tank.wait)) == []
    assert told(result.value(tank.waited)) is False


class Swinging(Component):
    source = "x = sin t, with no event. Invented."
    thing: Subject = role("thing")
    x = quantity(on=thing, unit=U, published=True)
    v = quantity(on=thing, unit=U, published=True)
    k = parameter(1 / T)
    move = law(of=x, rate=k * v)
    pull = law(of=v, rate=-(k * x))


def test_first_time_on_an_integrated_amount_that_nothing_watched() -> None:
    """Asked after the run, of a peak that lies between two of the integrator's steps."""
    cell = Cell("cell")
    swing = Swinging(thing=cell.subject("thing", "thing"))
    start: dict[Any, Any] = {swing.x: 0 * U, swing.v: 1 * U}
    result = run(compose(cell, swing), label="swing", until=3 * T, start=start).execute()
    for level in ("0.5", "0.99", "0.9999", "0.999999"):
        found = result.first_time(swing.x >= Fraction(level) * U)
        assert moment(found) == pytest.approx(asin(float(level)), abs=1e-6), level
    assert moment(result.first_time(swing.v <= 0 * U)) == pytest.approx(pi / 2, abs=1e-8)
    assert moment(result.first_time(swing.x >= Fraction("1.000001") * U)) is None


# ----- an amount cannot be drawn below nothing --------------------------------------------------


class FromRest(Component):
    source = "A drain whose rate starts at nothing and grows. Invented."
    thing: Subject = role("thing")
    tank: Stock = reads_amount(U)
    got: Stock = reads_amount(U)
    v = quantity(on=thing, unit=U, published=True)
    k = parameter(1 / T)
    push = law(of=v, rate=1 * U / T)
    out = flow(source=tank, target=got, rate=k * v, publish_total=True)


@pytest.mark.parametrize(("holds", "at"), [(Fraction(0), 0.0), (Fraction(1, 2), 1.0)])
def test_an_empty_stock_drained_by_a_rate_that_starts_at_nothing(holds: Fraction, at: float) -> None:
    """At the first instant the rate is zero, and just after it is not.

    With an empty tank the run took material the tank did not have, and gave
    no finding.
    """
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    tank, got = cell.stock(thing, "tank", U), cell.stock(thing, "got", U)
    rig = FromRest(thing=thing, tank=tank, got=got)
    start: dict[Any, Any] = {tank: holds * U, got: 0 * U, rig.v: 0 * U}
    result = run(compose(cell, rig), label="rest", until=3 * T, start=start).execute()
    assert codes(result) == ["overdrawn-stock"]
    finding = result.findings[0]
    assert finding.at is not None
    assert float(finding.at.value) == pytest.approx(at, abs=1e-8)
    assert "fromrest.out" in finding.where
    assert isinstance(result.value(tank), Unknown)
    if at:
        assert near(result.value(got, Fraction(1, 2) * T)) == pytest.approx(1 / 8, rel=1e-8)
        assert isinstance(result.value(got, 2 * T), Unknown)


# ----- two changes at one instant ---------------------------------------------------------------


def racing(power: int, falling: bool) -> tuple[Result, Any]:
    reached = Fraction(2) ** (power + 1) / (power + 1)

    def raised(v: Any) -> Any:
        out = v
        for _ in range(power - 1):
            out = out * v
        return out

    per = T
    for _ in range(power - 1):
        per = per * U

    class Race(Component):
        source = "A threshold reached at exactly 2 T, against a wait that ends at 2 T. Invented."
        thing: Subject = role("thing")
        x = quantity(on=thing, unit=U, published=True)
        v = quantity(on=thing, unit=U, published=True)
        taken = published(flag(on=thing))
        done = published(flag(on=thing))
        k = parameter(1 / per)
        dv = law(of=v, rate=1 * U / T)
        dx = law(of=x, rate=-(k * raised(v)) if falling else k * raised(v))
        grab = event(
            when=((x <= (100 - reached) * U) if falling else (x >= reached * U)) & ~done,
            sets=[taken.to(True)],
        )
        finish = event(after=held(~taken, 2 * T), sets=[done.to(True)])

    cell = Cell("cell")
    race = Race(thing=cell.subject("thing", "thing"))
    start: dict[Any, Any] = {race.x: (100 if falling else 0) * U, race.v: 0 * U, race.taken: False, race.done: False}
    made = run(compose(cell, race), label="race", until=3 * T, start=start, waits_start_at_zero=True)
    return made.execute(), race


@pytest.mark.parametrize("power", [1, 5, 6, 7, 9])
@pytest.mark.parametrize("falling", [False, True])
def test_a_located_threshold_that_ties_with_a_wait_is_left_open(power: int, falling: bool) -> None:
    """Each event defeats the other, and nobody ranked them.

    The integrator found the threshold a rounding error before or after 2 T,
    and that error chose the winner without a finding.
    """
    result, race = racing(power, falling)
    assert codes(result) == ["unsettled-order"]
    assert len(result.histories) == 2
    assert {tuple(event for _, event in history) for history in happened(result)} == {
        ("race.grab",),
        ("race.finish",),
    }
    for history in happened(result):
        assert history[0][0] == pytest.approx(2, abs=1e-8)


def paired(kx: int, x0: int, kz: int, z0: int) -> tuple[Result, Any]:
    class Pair(Component):
        source = "Two decays that pass their thresholds at the same instant, ln 2. Invented."
        thing: Subject = role("thing")
        x = quantity(on=thing, unit=U, published=True)
        z = quantity(on=thing, unit=U, published=True)
        a_done = published(flag(on=thing))
        b_done = published(flag(on=thing))
        k1 = parameter(Fraction(kx) / T)
        k2 = parameter(Fraction(kz) / T)
        dx = law(of=x, rate=-(k1 * x))
        dz = law(of=z, rate=-(k2 * z))
        a = event(when=(x <= 1 * U) & ~b_done, sets=[a_done.to(True)])
        b = event(when=(z <= 1 * U) & ~a_done, sets=[b_done.to(True)])

    cell = Cell("cell")
    pair = Pair(thing=cell.subject("thing", "thing"))
    start: dict[Any, Any] = {pair.x: x0 * U, pair.z: z0 * U, pair.a_done: False, pair.b_done: False}
    return run(compose(cell, pair), label="pair", until=2 * T, start=start).execute(), pair


@pytest.mark.parametrize("rates", [(1, 2, 1, 2), (1, 2, 2, 4), (2, 4, 1, 2), (1, 2, 3, 8), (3, 8, 1, 2)])
def test_two_located_thresholds_at_one_instant_are_left_open(rates: tuple[int, int, int, int]) -> None:
    result, pair = paired(*rates)
    assert codes(result) == ["unsettled-order"]
    assert {tuple(event for _, event in history) for history in happened(result)} == {
        ("pair.a",),
        ("pair.b",),
    }
    for history in happened(result):
        assert history[0][0] == pytest.approx(log(2), abs=1e-8)


def zero_wait(strict: bool, duration: Fraction, other: int) -> tuple[Result, Any, Stock]:
    class Tank(Component):
        source = "A wait on a comparison, possibly of no time. Invented."
        thing: Subject = role("thing")
        level: Stock = reads_amount(U)
        out: Stock = reads_amount(U)
        went = published(flag(on=thing))
        unrelated = signal(False, then=[(other * T, True)])
        fill = flow(source=external("tap"), target=level, rate=1 * U / T)
        go = event(
            after=held((level > 1 * U) if strict else (level >= 1 * U), duration * T),
            sets=[went.to(True)],
        )
        spill = flow(source=external("x"), target=out, rate=when(went, 1 * U / T))

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    level, out = cell.stock(thing, "level", U), cell.stock(thing, "out", U)
    tank = Tank(thing=thing, level=level, out=out)
    start: dict[Any, Any] = {level: 0 * U, out: 0 * U, tank.went: False}
    made = run(compose(cell, tank), label="zero wait", until=5 * T, start=start, waits_start_at_zero=True)
    return made.execute(), tank, out


@pytest.mark.parametrize("strict", [False, True])
@pytest.mark.parametrize("duration", [Fraction(0), Fraction(1, 2)])
@pytest.mark.parametrize("other", [10, 3])
def test_a_wait_of_no_time_acts_when_its_condition_begins(
    strict: bool, duration: Fraction, other: int
) -> None:
    """With a strict comparison and no wait, the event acted only when something else changed."""
    result, tank, out = zero_wait(strict, duration, other)
    assert result.status == "settled"
    assert result.occurrences(tank.go) == Known((Quantity(1 + duration, T),))
    assert result.value(out) == Known(Quantity(4 - duration, U))


class QuadA(Component):
    source = "Two readers that two others defeat only together. Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    p = published(flag(on=thing))
    q = published(flag(on=thing))
    done1 = published(flag(on=thing))
    done2 = published(flag(on=thing))
    a = event(when=go, sets=[p.to(True)])
    c = event(when=go, sets=[q.to(True)])
    r1 = event(when=go & ~(p & q), sets=[done1.to(True)])
    r2 = event(when=go & ~(p & q), sets=[done2.to(True)])


class QuadB(Component):
    source = "The same, with the two readers' names exchanged. Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    p = published(flag(on=thing))
    q = published(flag(on=thing))
    done1 = published(flag(on=thing))
    done2 = published(flag(on=thing))
    a = event(when=go, sets=[p.to(True)])
    c = event(when=go, sets=[q.to(True)])
    r2 = event(when=go & ~(p & q), sets=[done1.to(True)])
    r1 = event(when=go & ~(p & q), sets=[done2.to(True)])


@pytest.mark.parametrize("kind", [QuadA, QuadB])
def test_what_is_open_for_one_of_two_like_events_is_open_for_the_other(kind: type[Component]) -> None:
    """The two readers differ in nothing but their names. One was left open and one was not."""
    cell = Cell("cell")
    quad: Any = kind(thing=cell.subject("thing", "thing"))
    start: dict[Any, Any] = {quad.p: False, quad.q: False, quad.done1: False, quad.done2: False}
    result = run(compose(cell, quad), label="quad", until=2 * T, start=start).execute()
    assert result.status == "open"
    assert len(result.histories) == 4
    for flag_ in (quad.done1, quad.done2):
        answer = result.value(flag_)
        assert isinstance(answer, Alternatives)
        assert sorted(str(told(outcome)) for _, outcome in answer.outcomes) == [
            "False",
            "False",
            "True",
            "True",
        ]
    outcomes = {
        (history.answer(quad.done1.key, result.until.value, False), history.answer(quad.done2.key, result.until.value, False))
        for history in result.histories
    }
    assert len(outcomes) == 4


# ----- many changes close together --------------------------------------------------------------


class Saw(Component):
    source = "A level that fills and drains fifty times in a hundredth of a time unit. Invented."
    thing: Subject = role("thing")
    level: Stock = reads_amount(U)
    draining = published(flag(on=thing))
    active = signal(True, then=[(Fraction(1, 100) * T, False)])
    r = parameter(10**4 * U / T)
    fill = flow(source=external("tap"), target=level, rate=when(active & ~draining, r), publish_total=True)
    drain = flow(source=level, target=external("sink"), rate=when(active & draining, r), publish_total=True)
    top = event(when=level >= 1 * U, sets=[draining.to(True)], once=False)
    bottom = event(when=level <= 0 * U, sets=[draining.to(False)], once=False)


def saw(horizon: int) -> tuple[Run, Saw, Stock]:
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    level = cell.stock(thing, "level", U)
    made = Saw(thing=thing, level=level)
    start: dict[Any, Any] = {level: 0 * U, made.draining: False}
    return run(compose(cell, made), label="saw", until=horizon * T, start=start), made, level


@pytest.mark.parametrize("horizon", [1, 10**3, 10**6, 10**9])
def test_evenly_spaced_changes_are_followed_however_long_the_run(horizon: int) -> None:
    """A hundred changes, evenly spaced, and then nothing.

    In a long run each gap was shorter than the run 'resolves', and the burst
    was reported as changes accumulating at one instant.
    """
    made, component, level = saw(horizon)
    result = made.execute()
    assert result.status == "settled"
    assert len(times(result.occurrences(component.top))) == 50
    assert result.value(component.fill.total) == Known(50 * U)
    assert result.value(level) == Known(0 * U)


def test_stopping_inside_a_burst_changes_nothing() -> None:
    made, component, level = saw(10**6)
    whole = made.execute()
    saved: Saved | None = None
    stop = Fraction(0)
    while stop < Fraction(1, 100):
        stop += Fraction(3, 1000)
        part = made.execute(until=stop * T) if saved is None else made.resume(saved, until=stop * T)
        saved = Saved.from_json(part.saved().to_json())
    assert saved is not None
    again = made.resume(saved)
    assert again.status == whole.status == "settled"
    assert again.occurrences(component.top) == whole.occurrences(component.top)
    assert again.value(component.fill.total) == Known(50 * U)


def waiting(policy: Interrupt) -> tuple[Run, Any]:
    class Rig(Component):
        source = "A level that rises and falls past a threshold, with repeating events. Invented."
        thing: Subject = role("thing")
        level: Stock = reads_amount(U)
        pool: Stock = reads_amount(U)
        sw = signal(True, then=[(3 * T, False), (Fraction(9, 2) * T, True), (6 * T, False)])
        high = published(flag(on=thing))
        seen = published(flag(on=thing))
        k = parameter(0.5 / T)
        fill = flow(source=external("tap"), target=level, rate=when(sw, 2 * U / T), publish_total=True)
        leak = flow(source=level, target=pool, rate=k * level, publish_total=True)
        up = event(when=level >= 2 * U, sets=[high.to(True)], once=False)
        down = event(when=level < 2 * U, sets=[high.to(False)], once=False)
        late = event(after=held(high, 1 * T, on_interrupt=policy), sets=[seen.to(True)], once=False)

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    level, pool = cell.stock(thing, "level", U), cell.stock(thing, "pool", U)
    rig = Rig(thing=thing, level=level, pool=pool)
    start: dict[Any, Any] = {level: 0 * U, pool: 0 * U, rig.high: False, rig.seen: False}
    made = run(compose(cell, rig), label="rig", until=8 * T, start=start, waits_start_at_zero=True)
    return made, rig


@pytest.mark.parametrize("policy", list(Interrupt))
@pytest.mark.parametrize("stop", [Fraction(1, 1000), Fraction(18669, 5000), Fraction(5)])
def test_a_repeating_event_is_not_renewed_by_the_state_just_after_an_instant(
    policy: Interrupt, stop: Fraction
) -> None:
    """A run stopped and resumed gives the events of the run that was not stopped.

    An event that may act again is renewed when its condition stops holding at
    an instant. Judging late events on the state just after the instant
    renewed it as well, and it acted twice at one time.
    """
    made, rig = waiting(policy)
    whole = made.execute()
    part = made.execute(until=stop * T)
    again = made.resume(Saved.from_json(part.saved().to_json()))
    assert [[event for _, event in history] for history in happened(again)] == [
        [event for _, event in history] for history in happened(whole)
    ]
    for one, two in zip(happened(again)[0], happened(whole)[0]):
        assert one[0] == pytest.approx(two[0], abs=1e-6)
    seen = [event for _, event in happened(whole)[0]]
    assert all(a != b for a, b in zip(seen, seen[1:]) if a in ("rig.up", "rig.down"))


# ----- sharing ----------------------------------------------------------------------------------


class Asker(Component):
    source = "Takes from a supply at the rate it asks for. Invented."
    supply: Stock = reads_amount(U)
    work: Stock = reads_amount(U)
    request = parameter(2 * U / T, nonnegative=True)
    use = flow(source=supply, target=work, rate=when(supply > 0, request), publish_total=True)


class RankedPool(Component):
    source = "A ceiling on a supply, and who is served first. Invented."
    supply: Stock = reads_amount(U)
    first: Flow = reads_flow(U / T)
    ceiling = parameter(2 * U / T, nonnegative=True)
    sharing = share(supply, capacity=when(supply > 0, ceiling), grant=priority(first))


def three(first_request: Fraction, ceiling: int) -> tuple[Result, list[Stock], Stock]:
    cell = Cell("cell")
    supply = cell.stock(cell.subject("pool", "pool"), "material", U)
    works = [cell.stock(cell.subject(name, name), "work", U) for name in "abc"]
    a, b, c = (Asker(supply=supply, work=work).named(name) for name, work in zip("abc", works))
    pool = RankedPool(supply=supply, first=a.use)
    result = run(
        compose(cell, a, b, c, pool),
        label="three",
        until=1 * T,
        start={supply: 100 * U, **{work: 0 * U for work in works}},
        parameters={
            a.request: first_request * U / T,
            b.request: 1 * U / T,
            c.request: 1 * U / T,
            pool.ceiling: ceiling * U / T,
        },
    ).execute()
    return result, works, supply


def test_claimants_nobody_ranked_get_nothing_when_nothing_is_left() -> None:
    """The first claimant takes the whole ceiling. Dividing nothing between two is not a question."""
    result, works, supply = three(Fraction(5), 2)
    assert result.status == "settled"
    assert [result.value(work) for work in works] == [Known(2 * U), Known(0 * U), Known(0 * U)]
    assert result.value(supply) == Known(98 * U)


def test_claimants_nobody_ranked_are_a_question_when_something_is_left() -> None:
    result, works, supply = three(Fraction(1), 2)
    assert codes(result) == ["unranked-claimants"]
    fits, works, supply = three(Fraction(1, 2), 3)
    assert fits.status == "settled"
    assert [fits.value(work) for work in works] == [
        Known(Fraction(1, 2) * U),
        Known(1 * U),
        Known(1 * U),
    ]


class Double(Component):
    source = "Spends one of each of two supplies in every turn. Invented."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    out: Stock = reads_amount(U)
    work = cycle(rate=4 * U / T, per_cycle=[spend(1, a), spend(1, b), form(1, out)], publish_extent=True)


class Single(Component):
    source = "Takes from one supply. Invented."
    supply: Stock = reads_amount(U)
    out: Stock = reads_amount(U)
    rate = parameter(1 * U / T)
    use = flow(source=supply, target=out, rate=rate, publish_total=True)


class PoolOf(Component):
    source = "A ceiling on a supply, shared in proportion. Invented."
    supply: Stock = reads_amount(U)
    ceiling = parameter(2 * U / T)
    sharing = share(supply, capacity=ceiling, grant=proportional)


def two_pools(ceiling_a: int, ceiling_b: int) -> tuple[Result, Stock, Stock]:
    cell = Cell("cell")
    box = cell.subject("box", "box")
    a, b = cell.stock(box, "a", U), cell.stock(box, "b", U)
    o1, o2 = cell.stock(box, "o1", U), cell.stock(box, "o2", U)
    double = Double(a=a, b=b, out=o1)
    single = Single(supply=a, out=o2)
    pool_a, pool_b = PoolOf(supply=a).named("pool_a"), PoolOf(supply=b).named("pool_b")
    result = run(
        compose(cell, double, single, pool_a, pool_b),
        label="two pools",
        until=1 * T,
        start={a: 100 * U, b: 100 * U, o1: 0 * U, o2: 0 * U},
        parameters={pool_a.ceiling: ceiling_a * U / T, pool_b.ceiling: ceiling_b * U / T},
    ).execute()
    return result, o1, o2


def test_a_claimant_on_two_supplies_of_which_one_is_short_is_settled() -> None:
    """Only the claimant draws on the short supply, and the other supply can meet everyone.

    Nothing is undecided. This was reported as a question about settling two
    policies together.
    """
    result, o1, o2 = two_pools(9, 2)
    assert result.status == "settled"
    assert (result.value(o1), result.value(o2)) == (Known(2 * U), Known(1 * U))
    result, o1, o2 = two_pools(3, 9)
    assert result.status == "settled"
    assert (result.value(o1), result.value(o2)) == (
        Known(Fraction(12, 5) * U),
        Known(Fraction(3, 5) * U),
    )


def test_a_claimant_on_two_supplies_that_are_both_short_is_a_question() -> None:
    result, o1, o2 = two_pools(3, 2)
    assert codes(result) == ["joint-grant"]


class SlidingPool(Component):
    source = "A ceiling that falls with the stock and passes through zero at 2 U. Invented."
    supply: Stock = reads_amount(U)
    k = parameter(1 / T)
    sharing = share(supply, capacity=k * (supply - 2 * U), grant=proportional)


def sliding(holds: int) -> tuple[Result, Stock]:
    cell = Cell("cell")
    supply = cell.stock(cell.subject("pool", "pool"), "s", U)
    w1 = cell.stock(cell.subject("a", "a"), "w", U)
    w2 = cell.stock(cell.subject("b", "b"), "w", U)
    a = Single(supply=supply, out=w1).named("a")
    b = Single(supply=supply, out=w2).named("b")
    pool = SlidingPool(supply=supply)
    result = run(
        compose(cell, a, b, pool),
        label="sliding",
        until=3 * T,
        start={supply: holds * U, w1: 0 * U, w2: 0 * U},
        parameters={a.rate: 2 * U / T, b.rate: 2 * U / T},
    ).execute()
    return result, supply


def test_a_capacity_below_zero_is_a_question_and_not_a_flow_backwards() -> None:
    result, supply = sliding(1)
    assert codes(result) == ["negative-capacity"]
    assert result.findings[0].where == ("pool.s", "slidingpool.sharing")
    assert isinstance(result.value(supply), Unknown)
    falling, supply = sliding(10)
    assert falling.status == "settled"
    true = 2 + 4 * exp(-1)  # 4 U/T until S = 6 U at 1 T, then S' = -(S - 2 U)
    assert near(falling.value(supply, 2 * T)) == pytest.approx(true, rel=1e-7)


# ----- what the result says ---------------------------------------------------------------------


class Ratio(Component):
    source = "A rate that divides by an amount. Invented."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    d: Stock = reads_amount(U)
    k = parameter(1 * U / T)
    late = signal(False, then=[(1 * T, True)])
    make = flow(source=external("y"), target=c, rate=k * a / b)
    later = flow(source=external("z"), target=d, rate=when(late, k * a / b))


def ratio(divisor: int) -> tuple[Result, Ratio, Stock, Stock]:
    cell = Cell("cell")
    box = cell.subject("box", "box")
    a, b, c, d = (cell.stock(box, name, U) for name in "abcd")
    made = Ratio(a=a, b=b, c=c, d=d)
    start: dict[Any, Any] = {a: 1 * U, b: divisor * U, c: 0 * U, d: 0 * U}
    return run(compose(cell, made), label="ratio", until=3 * T, start=start).execute(), made, c, d


def test_a_rate_that_cannot_be_evaluated_is_a_finding() -> None:
    """The run was called settled while two of its amounts were unknown."""
    result, made, c, d = ratio(0)
    assert result.status == "open"
    assert [(f.code, f.where, f.at) for f in result.findings] == [
        ("undefined-rate", ("ratio.make",), 0 * T),
        ("undefined-rate", ("ratio.later",), 1 * T),
    ]
    assert isinstance(result.value(c), Unknown)
    assert isinstance(result.value(d), Unknown)
    assert result.value(d, Fraction(1, 2) * T) == Known(0 * U)
    assert "status: open" in result.render()
    fine, made, c, d = ratio(2)
    assert fine.status == "settled"
    assert fine.value(c) == Known(Fraction(3, 2) * U)


class Tie(Component):
    source = "Two events that each defeat the other, and a wait behind one of them. Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    a_done = published(flag(on=thing))
    b_done = published(flag(on=thing))
    noted = published(flag(on=thing))
    a = event(when=go & ~b_done, sets=[a_done.to(True)])
    b = event(when=go & ~a_done, sets=[b_done.to(True)])
    note = event(after=held(a_done, 1 * T), sets=[noted.to(True)])


class Relax(Component):
    source = "An unrelated first-order exchange. Invented."
    s: Stock = reads_amount(U)
    out: Stock = reads_amount(U)
    k = parameter(Fraction(1, 2) / T)
    go = flow(source=s, target=out, rate=k * s, publish_total=True)


def test_histories_agree_about_an_amount_that_none_of_them_touched_differently() -> None:
    """The two histories split their numerical steps at different times.

    The exchange reads neither flag. Its amounts differed between the
    histories in the thirteenth digit, and were reported as depending on the
    order of the two events.
    """
    cell = Cell("cell")
    tie = Tie(thing=cell.subject("thing", "thing"))
    box = cell.subject("box", "box")
    s, out = cell.stock(box, "s", U), cell.stock(box, "out", U)
    relax = Relax(s=s, out=out)
    start: dict[Any, Any] = {tie.a_done: False, tie.b_done: False, tie.noted: False, s: 4 * U, out: 0 * U}
    made = run(compose(cell, tie, relax), label="tie", until=4 * T, start=start, waits_start_at_zero=True)
    result = made.execute()
    assert len(result.histories) == 2
    assert isinstance(result.value(tie.noted), Alternatives)
    for answer in (
        result.value(s),
        result.value(out),
        result.value(relax.go.total),
        result.change(s),
        result.unaccounted(s),
    ):
        assert isinstance(answer, Approximate), answer
    assert near(result.value(s)) == pytest.approx(4 * exp(-2), rel=1e-8)
    for source, answer in result.transfers(s).items():
        assert isinstance(answer, Approximate), source


def twice_tied() -> tuple[Result, Any]:
    class Rig(Component):
        source = "A tie whose winner decides when a second tie comes. Invented."
        thing: Subject = role("thing")
        level: Stock = reads_amount(U)
        a_out: Stock = reads_amount(U)
        b_out: Stock = reads_amount(U)
        winner = published(choice(on=thing, one_of=["a", "b", nothing]))
        second = published(choice(on=thing, one_of=["c", "d", nothing]))
        fill = flow(source=external("tap"), target=level, rate=1 * U / T)
        a = event(when=(level >= 2 * U) & winner.is_(nothing), sets=[winner.to("a")])
        b = event(when=(level >= 2 * U) & winner.is_(nothing), sets=[winner.to("b")])
        pay_a = flow(
            source=level, target=a_out, rate=when(winner.is_("a"), Fraction(1, 2) * U / T), publish_total=True
        )
        pay_b = flow(
            source=external("x"), target=b_out, rate=when(winner.is_("b"), 2 * U / T), publish_total=True
        )
        c = event(when=((a_out >= 1 * U) | (b_out >= 1 * U)) & second.is_(nothing), sets=[second.to("c")])
        d = event(when=((a_out >= 1 * U) | (b_out >= 1 * U)) & second.is_(nothing), sets=[second.to("d")])

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    level, a_out, b_out = (cell.stock(thing, name, U) for name in ("level", "a_out", "b_out"))
    rig = Rig(thing=thing, level=level, a_out=a_out, b_out=b_out)
    start: dict[Any, Any] = {level: 0 * U, a_out: 0 * U, b_out: 0 * U, rig.winner: nothing, rig.second: nothing}
    return run(compose(cell, rig), label="rig", until=6 * T, start=start).execute(), rig


def test_a_question_that_arises_at_two_times_is_listed_at_each() -> None:
    """The second tie comes at 4 T in one history and at 5/2 T in the other.

    The result listed it once, with one of the two times.
    """
    result, rig = twice_tied()
    assert len(result.histories) == 4
    listed = {(f.code, f.where, f.at) for f in result.findings}
    assert listed == {
        ("unsettled-order", ("rig.a", "rig.b", "thing.winner"), 2 * T),
        ("unsettled-order", ("rig.c", "rig.d", "thing.second"), Fraction(5, 2) * T),
        ("unsettled-order", ("rig.c", "rig.d", "thing.second"), 4 * T),
    }


class Filling(Component):
    source = "A tank that fills, and a wait behind its threshold. Invented."
    thing: Subject = role("thing")
    level: Stock = reads_amount(U)
    full = published(flag(on=thing))
    confirmed = published(flag(on=thing))
    fill = flow(source=external("tap"), target=level, rate=2 * U / T)
    reach = event(when=level >= 3 * U, sets=[full.to(True)])
    late = event(after=held(full, 1 * T), sets=[confirmed.to(True)])


@pytest.mark.parametrize("power", [6, 18, 21, 30])
def test_a_very_long_run_moves_no_early_event(power: int) -> None:
    """From 10^21 T the threshold at 3/2 T was placed at the opening instant, and called exact."""
    cell = Cell("cell")
    subject = cell.subject("tank", "tank")
    water = cell.stock(subject, "water", U)
    tank = Filling(thing=subject, level=water)
    start: dict[Any, Any] = {water: 0 * U, tank.full: False, tank.confirmed: False}
    made = run(compose(cell, tank), label="tank", until=10**power * T, start=start, waits_start_at_zero=True)
    result = made.execute()
    assert result.status == "settled"
    assert result.occurrences(tank.reach) == Known((Fraction(3, 2) * T,))
    assert result.occurrences(tank.late) == Known((Fraction(5, 2) * T,))
    assert result.value(tank.full, 1 * T) == Known(False)


class One(Component):
    source = "States the rate of change of an amount. Invented."
    x: Stock = reads_amount(U)
    rise = law(of=x, rate=1 * U / T)


class Two(Component):
    source = "States another rate of change of the same amount. Invented."
    x: Stock = reads_amount(U)
    rise = law(of=x, rate=2 * U / T)


def test_two_laws_for_one_quantity_are_refused() -> None:
    """Two authors each said what the rate of change of x equals. One of them was used."""
    cell = Cell("cell")
    x = cell.stock(cell.subject("box", "box"), "x", U)
    made = run(compose(cell, One(x=x), Two(x=x)), label="two laws", until=2 * T, start={x: 0 * U})
    with pytest.raises(ExecutionRefused) as refused:
        made.execute()
    assert [finding.code for finding in refused.value.findings] == ["two-laws"]
    assert refused.value.findings[0].where == ("box.x", "one.rise", "two.rise")

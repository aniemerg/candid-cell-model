"""What a third independent review found, kept as tests.

A third reviewer, who was told not to repeat the first two, tried the engine
where its parts meet: a threshold crossed slowly, a stretch that opens on a
threshold, a threshold that pushes back, a run stopped at an awkward time.
Each test here is one of that reviewer's models, with the outcome the reviewer
showed to be right. The components are invented for the tests.
"""

from __future__ import annotations

import time
from fractions import Fraction
from math import exp, log
from typing import Any

import pytest

from cellmodel import (
    Alternatives,
    Approximate,
    Cell,
    Component,
    ExecutionRefused,
    Flow,
    Inapplicable,
    Known,
    Quantity,
    Run,
    Saved,
    Stock,
    Subject,
    T,
    U,
    Unknown,
    Variable,
    balance,
    compose,
    control,
    either_order,
    event,
    external,
    first,
    flag,
    flow,
    held,
    law,
    left_edge,
    parameter,
    proportional,
    published,
    reads_amount,
    reads_flow,
    reads_variable,
    role,
    run,
    share,
    signal,
    when,
)
from cellmodel.result import Result


def near(answer: object) -> float:
    """The number in an exact or an approximate answer."""
    assert isinstance(answer, (Known, Approximate)), answer
    assert isinstance(answer.value, Quantity)
    return float(answer.value.value)


def told(answer: object) -> object:
    """What an exact or an approximate answer says."""
    assert isinstance(answer, (Known, Approximate)), answer
    return answer.value


def codes(result: Result) -> list[str]:
    return [finding.code for finding in result.findings]


def through_json(run_: Run, stop: Fraction) -> Result:
    """The run stopped at one time, saved as text, and resumed to its horizon."""
    part = run_.execute(until=stop * T)
    return run_.resume(Saved.from_json(part.saved().to_json()))


# ----- the tolerance holds after a threshold crossed slowly --------------------------------------


def switched(subject: str, threshold: int, fast: int, v0: int, horizon: int) -> tuple[Run, Stock]:
    class Rig(Component):
        source = "A conversion that a slowly rising amount switches on. Invented."
        s: Stock = reads_amount(U)
        x: Stock = reads_amount(U)
        w: Stock = reads_amount(U)
        v: Stock = reads_amount(U)
        k = parameter(Fraction(1, 1000) / T)
        rate = parameter(fast / T)
        conv = flow(source=s, target=x, rate=k * s)
        work = flow(source=w, target=v, rate=when(x >= threshold * U, rate * w))

    cell = Cell("cell")
    held_by = cell.subject(subject, subject)
    s, x, w, v = (cell.stock(held_by, name, U) for name in "sxwv")
    start: dict[Any, Any] = {s: 1000 * U, x: 1000 * U, w: 1 * U, v: v0 * U}
    made = run(compose(cell, Rig(s=s, x=x, w=w, v=v)), label="rig", until=horizon * T, start=start)
    return made, w


@pytest.mark.parametrize("subject", ["a", "p", "zz"])
@pytest.mark.parametrize("threshold", [1001, 1003, 1005])
def test_a_rate_that_jumps_at_a_threshold_is_not_counted_as_rounding(subject: str, threshold: int) -> None:
    """x rises by a part in a million each T and switches a conversion on as it passes.

    The engine allows for rounding in a rate by nudging the amounts it reads.
    Just past the threshold a nudge crossed back and found the whole rate
    gone. That was counted as rounding, and the next stretch was integrated
    with no error control: wrong in the fifth digit, labelled 1e-9, and
    different when the subject that held x was renamed.
    """
    made, w = switched(subject, threshold, 1, 5, 10)
    opened = -1000 * log(1 - (threshold - 1000) / 1000)
    result = made.execute()
    assert result.status == "settled"
    for at in (Fraction(round((opened + 1) * 10**6), 10**6), Fraction(10)):
        exact = exp(-(float(at) - opened))
        assert near(result.value(w, at=at * T)) == pytest.approx(exact, rel=1e-7)


def test_a_fast_rate_switched_on_at_a_threshold_is_followed_to_the_tolerance() -> None:
    made, w = switched("p", 1003, 40, 5, 6)
    opened = -1000 * log(1 - 3 / 1000)
    at = Fraction(round((opened + 0.1) * 10**6), 10**6)
    assert near(made.execute().value(w, at=at * T)) == pytest.approx(exp(-40 * (float(at) - opened)), rel=1e-6)


# ----- an amount far below its largest size ------------------------------------------------------


class Turn(Component):
    source = "An amount that decays until a signal and grows after it. Invented."
    x: Stock = reads_amount(U)
    k = parameter(1 / T)
    back = signal(False, then=[(20 * T, True)])
    fall = flow(source=x, target=external("sink"), rate=when(~back, k * x))
    rise = flow(source=external("tap"), target=x, rate=when(back, k * x))


def test_an_amount_that_falls_far_and_grows_back_keeps_the_tolerance() -> None:
    """x falls to two billionths of where it began and grows back to it.

    The error allowed was a fixed fraction of the largest size x had reached,
    which at the bottom was one part in two thousand of x itself. Growing
    back multiplied it, and the answer was wrong in the fifth digit. An
    amount that is not nothing is now followed to the tolerance.
    """
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    x = cell.stock(thing, "x", U)
    start: dict[Any, Any] = {x: 1 * U}
    result = run(compose(cell, Turn(x=x)), label="turn", until=40 * T, start=start).execute()
    assert near(result.value(x, at=20 * T)) == pytest.approx(exp(-20), rel=1e-7)
    assert near(result.value(x)) == pytest.approx(1, rel=1e-6)


# ----- a short stretch right after a threshold ---------------------------------------------------


class Ramp(Component):
    source = "A tank whose second inflow opens at a level. Invented."
    level: Stock = reads_amount(U)
    k = parameter(1 / T)
    fill = flow(source=external("tap"), target=level, rate=1 * U / T)
    grow = flow(source=external("more"), target=level, rate=when(level >= 3 * U, k * level))


@pytest.mark.parametrize("past", [Fraction(1, 10**3), Fraction(1, 10**6), Fraction(1, 10**9)])
def test_a_run_that_ends_just_after_a_threshold_ends(past: Fraction) -> None:
    """The level reaches 3 U at exactly 3 T, and the run ends a moment later.

    A stretch that short was given steps too short for the level to change
    at all in floating point. Time went on, the level stood still, and after
    half a minute the run gave up with everything unknown.
    """
    cell = Cell("cell")
    level = cell.stock(cell.subject("s", "s"), "level", U)
    start: dict[Any, Any] = {level: 0 * U}
    made = run(compose(cell, Ramp(level=level)), label="ramp", until=(3 + past) * T, start=start)
    began = time.perf_counter()
    result = made.execute()
    assert time.perf_counter() - began < 5
    assert result.status == "settled"
    assert near(result.value(level)) == pytest.approx(4 * exp(float(past)) - 1, rel=1e-9)


class Thermostat(Component):
    source = "A heater switched on by an event when the amount is low. Invented."
    thing: Subject = role("thing")
    x: Stock = reads_amount(U)
    k = parameter(1 / T)
    on = published(flag(on=thing))
    cool = flow(source=x, target=external("sink"), rate=k * x)
    heat = flow(source=external("heater"), target=x, rate=when(on, 3 * U / T))
    low = event(when=x <= 1 * U, sets=[on.to(True)], once=False)
    high = event(when=x >= 3 * U, sets=[on.to(False)], once=False)


def thermostat() -> tuple[Run, Stock]:
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    x = cell.stock(thing, "x", U)
    rig = Thermostat(thing=thing, x=x)
    start: dict[Any, Any] = {x: 2 * U, rig.on: False}
    return run(compose(cell, rig), label="thermostat", until=2 * T, start=start), x


@pytest.mark.parametrize("past", [1e-3, 1e-6, 1e-8, 1e-9])
def test_a_run_stopped_just_after_an_event_equals_the_whole_run(past: float) -> None:
    """The heater comes on at ln 2. Stopping a moment later must change nothing."""
    made, x = thermostat()
    stop = Fraction(round((log(2) + past) * 10**12), 10**12)
    began = time.perf_counter()
    part = made.execute(until=stop * T)
    assert time.perf_counter() - began < 5
    assert part.status == "settled"
    assert near(part.value(x)) == pytest.approx(near(made.execute().value(x, at=stop * T)), rel=1e-9)
    assert near(through_json(made, stop).value(x)) == pytest.approx(3 - 4 * exp(-2), rel=1e-8)


# ----- a threshold the far side does not leave ---------------------------------------------------


def drained(kind: str, strict: bool) -> tuple[Run, Stock, Any]:
    class Drain(Component):
        source = "A drain that runs while the level is at or above a mark. Invented."
        level: Stock = reads_amount(U)
        k = parameter(1 / T)
        zero = parameter(0 / T)
        above = level > 4 * U if strict else level >= 4 * U
        if kind == "first-order":
            drain = flow(source=level, target=external("sink"), rate=when(above, k * level), publish_total=True)
        else:
            drain = flow(source=level, target=external("sink"), rate=when(above, 1 * U / T), publish_total=True)
        if kind == "integrated":
            back = flow(source=external("nowhere"), target=level, rate=zero * level)

    cell = Cell("cell")
    level = cell.stock(cell.subject("s", "s"), "level", U)
    rig = Drain(level=level)
    start: dict[Any, Any] = {level: Fraction(9, 2) * U}
    return run(compose(cell, rig), label=kind, until=2 * T, start=start), level, rig


@pytest.mark.parametrize("kind", ["constant", "integrated", "first-order"])
@pytest.mark.parametrize("stop", [None, Fraction(1, 4), Fraction(1, 2), Fraction(1)])
def test_a_drain_down_to_a_mark_it_includes_has_no_continuation_however_it_is_run(
    kind: str, stop: Fraction | None
) -> None:
    """The drain runs while level >= 4 U, and nothing else moves the level.

    At 4 U the drain still runs. Just below, it does not, and the level
    cannot get there. Computed exactly, the engine said so. Integrated, it
    landed a hair below 4 U and called the run settled, and stopped at the
    instant of arrival it said so again. One description had three answers.
    """
    made, level, rig = drained(kind, strict=False)
    arrival = log(9 / 8) if kind == "first-order" else 0.5
    result = made.execute() if stop is None else through_json(made, stop)
    assert result.status == "open"
    assert codes(result) == ["no-continuation"]
    finding = result.findings[0]
    assert finding.where == (rig.drain.key,)
    assert finding.at is not None
    assert float(finding.at.value) == pytest.approx(arrival, abs=1e-8)
    assert isinstance(result.value(level), Unknown)
    just_before = Fraction(round((arrival - 0.01) * 10**6), 10**6)
    if stop is None or stop < just_before:
        assert near(result.value(level, at=just_before * T)) > 4


@pytest.mark.parametrize("kind", ["constant", "integrated", "first-order"])
def test_a_drain_down_to_a_mark_it_excludes_stops_on_the_mark(kind: str) -> None:
    """With level > 4 U the drain is off on the mark itself, and the level rests there."""
    made, level, rig = drained(kind, strict=True)
    result = made.execute()
    assert result.status == "settled"
    assert near(result.value(level)) == pytest.approx(4, abs=1e-9)
    assert near(result.value(rig.drain.total)) == pytest.approx(0.5, abs=1e-9)


# ----- a threshold the far side pushes back from ---------------------------------------------------


def sliding(threshold: Fraction, horizon: int) -> tuple[Run, Stock, Stock, Any]:
    class Slide(Component):
        source = "A feed, and a drain that outruns it from a threshold up. Invented."
        s: Stock = reads_amount(U)
        x: Stock = reads_amount(U)
        k = parameter(Fraction(1, 4) / T)
        feed = flow(source=s, target=x, rate=k * s, publish_total=True)
        drain = flow(
            source=x, target=external("sink"), rate=when(x >= threshold * U, 2 * U / T), publish_total=True
        )

    cell = Cell("cell")
    p = cell.subject("p", "p")
    s, x = cell.stock(p, "s", U), cell.stock(p, "x", U)
    rig = Slide(s=s, x=x)
    start: dict[Any, Any] = {s: 4 * U, x: 0 * U}
    return run(compose(cell, rig), label="slide", until=horizon * T, start=start), s, x, rig


@pytest.mark.parametrize("threshold", [Fraction(1), Fraction(1, 2), Fraction(3, 10), Fraction(1, 3), Fraction(11, 10)])
@pytest.mark.parametrize("horizon", [2, 5, 10])
def test_a_threshold_that_pushes_back_is_reported_at_the_first_arrival(threshold: Fraction, horizon: int) -> None:
    """x rises to the threshold, where a drain twice as fast as the feed switches on.

    It can neither pass nor fall back. The engine saw this only if the
    arithmetic happened to land on the threshold. Otherwise it located one
    crossing after another: for some thresholds for minutes, for one for a
    quarter of an hour, ending in a finding about its own effort. The time it
    gave, and the finding, depended on the horizon.
    """
    made, s, x, rig = sliding(threshold, horizon)
    arrival = -4 * log(1 - float(threshold) / 4)
    began = time.perf_counter()
    result = made.execute()
    assert time.perf_counter() - began < 5
    assert codes(result) == ["no-continuation"]
    finding = result.findings[0]
    assert finding.where == (rig.drain.key,)
    assert finding.at is not None
    assert float(finding.at.value) == pytest.approx(arrival, abs=1e-8)
    assert len(result.histories[0].branch.segments) <= 4
    assert isinstance(result.value(x), Unknown)
    # The feed does not depend on what is in question, and stays known.
    assert near(result.value(s)) == pytest.approx(4 * exp(-horizon / 4), rel=1e-8)
    assert near(result.value(rig.feed.total)) == pytest.approx(4 - 4 * exp(-horizon / 4), rel=1e-8)


class TwoDrains(Component):
    source = "Two drains with their own rule for an empty stock, and a steady refill. Invented."
    x: Stock = reads_amount(U)
    out1 = flow(source=x, target=external("a"), rate=when(x > 0 * U, 2 * U / T), publish_total=True)
    out2 = flow(source=x, target=external("b"), rate=when(x > 0 * U, 1 * U / T), publish_total=True)
    refill = flow(source=external("tap"), target=x, rate=1 * U / T, publish_total=True)


def test_a_boundary_with_no_continuation_names_only_the_rates_that_switch() -> None:
    """The refill is 1 U/T whatever the drains do. It was named, and its total lost."""
    cell = Cell("cell")
    x = cell.stock(cell.subject("s", "s"), "x", U)
    rig = TwoDrains(x=x)
    start: dict[Any, Any] = {x: 3 * U}
    result = run(compose(cell, rig), label="two", until=3 * T, start=start).execute()
    assert codes(result) == ["no-continuation"]
    assert result.findings[0].where == (rig.out1.key, rig.out2.key)
    assert result.value(rig.refill.total) == Known(3 * U)
    assert isinstance(result.value(rig.out1.total), Unknown)


# ----- sharing with a claimant that returns material ---------------------------------------------


class Back(Component):
    source = "An exchange that runs backwards. Invented."
    pool: Stock = reads_amount(U)
    side: Stock = reads_amount(U)
    r = parameter(-1 * U / T)
    ex = flow(source=pool, target=side, rate=r)


class Take(Component):
    source = "A plain draw. Invented."
    pool: Stock = reads_amount(U)
    work: Stock = reads_amount(U)
    r = parameter(1 * U / T)
    use = flow(source=pool, target=work, rate=r)


class Ceiling(Component):
    source = "A proportional policy. Invented."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 * U / T, nonnegative=True)
    sharing = share(pool, capacity=ceiling, grant=proportional)


@pytest.mark.parametrize(
    ("returning", "drawing", "ceiling", "granted"),
    [
        (-1, None, 2, (-1, None)),
        (-1, None, Fraction(1, 2), (-1, None)),
        (-1, 1, 2, (-1, 1)),
        (-3, 1, 2, (-3, 1)),
        (-1, 3, 2, (-1, 2)),
    ],
)
def test_a_claimant_that_returns_material_takes_no_part_in_the_sharing(
    returning: int, drawing: int | None, ceiling: Fraction, granted: tuple[int, int | None]
) -> None:
    """A policy limits what is drawn. One claimant here puts material back.

    The policy scaled every request by the capacity over their sum. With a
    sum below zero that turned a return of 1 U/T into a draw of 2 U/T, and
    with a sum of zero it granted nobody anything. A return is now granted
    as asked, and does not raise the capacity for the others.
    """
    cell = Cell("cell")
    s = cell.subject("s", "s")
    pool, side, work = (cell.stock(s, name, U) for name in ("pool", "side", "work"))
    back, policy, take = Back(pool=pool, side=side), Ceiling(pool=pool), Take(pool=pool, work=work)
    parts: list[Any] = [cell, back, policy]
    parameters: dict[Any, Any] = {back.r: returning * U / T, policy.ceiling: ceiling * U / T}
    if drawing is not None:
        parts.append(take)
        parameters[take.r] = drawing * U / T
    start: dict[Any, Any] = {pool: 10 * U, side: 10 * U, work: 0 * U}
    result = run(
        compose(*parts), label="share", until=1 * T, start=start, parameters=parameters
    ).execute()
    assert result.status == "settled"
    assert result.rate(back.ex) == Known(granted[0] * U / T)
    if granted[1] is not None:
        assert result.rate(take.use) == Known(granted[1] * U / T)


class Exchange(Component):
    source = "An exchange that runs toward the fuller side. Invented."
    pool: Stock = reads_amount(U)
    side: Stock = reads_amount(U)
    k = parameter(1 / T)
    ex = flow(source=pool, target=side, rate=k * (pool - side))


def test_a_policy_that_never_binds_leaves_a_reversible_exchange_alone() -> None:
    def pool_at_one(with_policy: bool) -> tuple[Result, Stock]:
        cell = Cell("cell")
        s = cell.subject("s", "s")
        pool, side = cell.stock(s, "pool", U), cell.stock(s, "side", U)
        parts: list[Any] = [cell, Exchange(pool=pool, side=side)]
        parameters: dict[Any, Any] = {}
        if with_policy:
            policy = Ceiling(pool=pool)
            parts.append(policy)
            parameters[policy.ceiling] = 100 * U / T
        start: dict[Any, Any] = {pool: 1 * U, side: 3 * U}
        made = run(compose(*parts), label="ex", until=1 * T, start=start, parameters=parameters)
        return made.execute(), pool

    plain, pool = pool_at_one(False)
    shared, pool_shared = pool_at_one(True)
    assert shared.status == "settled"
    assert near(shared.value(pool_shared)) == pytest.approx(2 - exp(-2), rel=1e-8)
    assert near(shared.value(pool_shared)) == pytest.approx(near(plain.value(pool)), rel=1e-12)


# ----- ordering rules that contradict each other -------------------------------------------------


class Pair(Component):
    source = "Two events, each of which defeats the other. Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    x = published(flag(on=thing))
    y = published(flag(on=thing))
    a = event(when=go & ~y, sets=[x.to(True)])
    b = event(when=go & ~x, sets=[y.to(True)])


@pytest.mark.parametrize("second", ["reversed", "either"])
def test_two_rules_for_one_pair_of_events_are_refused(second: str) -> None:
    """One rule says a first. Another says b first, or that either order is kept.

    The engine took whichever rule sorted first, so renaming an event
    changed the answer. A description that says both is refused.
    """
    cell = Cell("cell")
    rig = Pair(thing=cell.subject("thing", "thing"))
    other = first(rig.b, then=rig.a) if second == "reversed" else either_order(rig.a, rig.b)
    made = run(
        compose(cell, rig, rules=(first(rig.a, then=rig.b), other)),
        label="pair",
        until=2 * T,
        start={rig.x: False, rig.y: False},
    )
    assert "two-orders" in [d.code for d in made.check()]
    with pytest.raises(ExecutionRefused) as refused:
        made.execute()
    assert [d.code for d in refused.value.findings] == ["two-orders"]


class Ring(Component):
    source = "Three events, each to wait for the next. Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    x = published(flag(on=thing))
    y = published(flag(on=thing))
    z = published(flag(on=thing))
    a = event(when=go & ~z, sets=[x.to(True)])
    b = event(when=go & ~x, sets=[y.to(True)])
    c = event(when=go & ~y, sets=[z.to(True)])


def test_a_ring_of_priorities_is_reported_as_one() -> None:
    """a before b, b before c, c before a. None is left to act first.

    The engine reported that 200 passes of immediate actions had not
    settled. It had made none, and named no rule.
    """
    cell = Cell("cell")
    rig = Ring(thing=cell.subject("thing", "thing"))
    rules = (first(rig.a, then=rig.b), first(rig.b, then=rig.c), first(rig.c, then=rig.a))
    start: dict[Any, Any] = {rig.x: False, rig.y: False, rig.z: False}
    result = run(compose(cell, rig, rules=rules), label="ring", until=2 * T, start=start).execute()
    assert codes(result) == ["circular-priority"]
    finding = result.findings[0]
    assert finding.where == (rig.a.key, rig.b.key, rig.c.key)
    assert finding.at == 1 * T
    assert "first, then recheck" in finding.because
    assert result.histories[0].occurrences == ()
    assert isinstance(result.value(rig.x), Unknown)
    assert result.value(rig.x, at=Fraction(1, 2) * T) == Known(False)


class Moot(Component):
    source = "Three events. A priority keeps the middle one from ever acting. Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    x = published(flag(on=thing))
    y = published(flag(on=thing))
    z = published(flag(on=thing))
    a = event(when=go, sets=[x.to(True)])
    b = event(when=go & ~x, sets=[y.to(True)])
    c = event(when=go & ~y, sets=[z.to(True)])


@pytest.mark.parametrize("kept", [False, True])
def test_orders_that_end_in_the_same_state_are_one_history(kept: bool) -> None:
    """a acts before b, and then b cannot act. Whether c comes before b decides nothing.

    The engine kept two identical histories, called the result open, and
    asked whether c acts when b comes due.
    """
    cell = Cell("cell")
    rig = Moot(thing=cell.subject("thing", "thing"))
    rules: tuple[Any, ...] = (first(rig.a, then=rig.b),)
    if kept:
        rules = (*rules, either_order(rig.b, rig.c))
    start: dict[Any, Any] = {rig.x: False, rig.y: False, rig.z: False}
    result = run(compose(cell, rig, rules=rules), label="moot", until=2 * T, start=start).execute()
    assert result.status == "settled"
    assert result.findings == ()
    assert len(result.histories) == 1
    assert sorted(o.event for o in result.histories[0].occurrences) == [rig.a.key, rig.c.key]
    assert (result.value(rig.x), result.value(rig.y), result.value(rig.z)) == (
        Known(True),
        Known(False),
        Known(True),
    )


def test_orders_that_differ_are_still_kept() -> None:
    cell = Cell("cell")
    rig = Pair(thing=cell.subject("thing", "thing"))
    made = run(compose(cell, rig), label="pair", until=2 * T, start={rig.x: False, rig.y: False})
    result = made.execute()
    assert result.status == "open"
    assert len(result.histories) == 2
    assert isinstance(result.value(rig.x), Alternatives)


# ----- a balance in force while a recovered unknown is positive ----------------------------------


class Capped(Component):
    source = "A holding that follows a count until another holding is used up. Invented."
    P: Variable = reads_variable(U)
    C: Variable = reads_variable(U)
    S: Variable = reads_variable(U)
    grow = law(of=P, rate=1 * U / T)
    c_bal = balance(C, 8 * U - P)
    s_bal = balance(S, 2 * U + P, during=C > 0 * U)
    s_cap = balance(S, 10 * U, during=C <= 0 * U)


def test_a_balance_may_be_in_force_while_a_recovered_unknown_is_positive() -> None:
    """C is recovered from one balance, and decides which of two others gives S.

    The conditions were judged before anything was recovered, so neither
    held, S was unknown at every time, and the result was called settled.
    """
    cell = Cell("problem")
    P = cell.variable("P", U, start=0)
    C = cell.variable("C", U)
    S = cell.variable("S", U)
    result = run(compose(cell, Capped(P=P, C=C, S=S)), label="capped", until=10 * T).execute()
    assert result.status == "settled"
    for at, c, s in ((0, 8, 2), (3, 5, 5), (8, 0, 10), (9, -1, 10)):
        assert result.value(C, at=at * T) == Known(c * U)
        assert result.value(S, at=at * T) == Known(s * U)


# ----- labels ------------------------------------------------------------------------------------


class Curve(Component):
    source = "An amount fed at a rate that itself rises. Invented."
    y: Stock = reads_amount(U)
    x: Stock = reads_amount(U)
    k = parameter(1 / T)
    dy = flow(source=external("a"), target=y, rate=1 * U / T)
    dx = flow(source=external("b"), target=x, rate=k * y, publish_total=True)


def test_under_a_numerical_step_an_amount_held_still_is_not_called_exact() -> None:
    """x is t²/2. With a step of 1 T the method holds its rate at zero for the first step.

    A rate held at zero left the amount labelled exact: x was known to be
    0 U at 1 T, where it is ½ U.
    """
    cell = Cell("cell")
    s = cell.subject("s", "s")
    y, x = cell.stock(s, "y", U), cell.stock(s, "x", U)
    rig = Curve(y=y, x=x)
    start: dict[Any, Any] = {y: 0 * U, x: 0 * U}
    result = run(compose(cell, rig), label="curve", until=3 * T, start=start).solved_by(left_edge(1 * T)).execute()
    for at in (Fraction(1, 2), Fraction(1), Fraction(2)):
        assert isinstance(result.value(x, at=at * T), Approximate)
        assert isinstance(result.value(rig.dx.total, at=at * T), Approximate)
    assert isinstance(result.change(x, until=1 * T), Approximate)
    assert isinstance(result.first_time(x > 0 * U), Approximate)


class Waiting(Component):
    source = "A flow switched by a flag that an integrated amount could set. Invented."
    thing: Subject = role("thing")
    x: Stock = reads_amount(U)
    z: Stock = reads_amount(U)
    k = parameter(1 / T)
    f = published(flag(on=thing))
    g = published(flag(on=thing))
    decay = flow(source=x, target=external("sink"), rate=k * x)
    pay = flow(source=external("tap"), target=z, rate=when(~f, 1 * U / T), publish_total=True)
    high = event(when=x >= 3 * U, sets=[f.to(True)])
    slow = event(after=held(~f, 10 * T), sets=[g.to(True)])


@pytest.mark.parametrize("stop", [None, Fraction(1, 1000), Fraction(2), Fraction(4)])
def test_a_label_does_not_depend_on_where_the_run_was_stopped(stop: Fraction | None) -> None:
    """x is integrated, so that `high` has not acted is approximate, and so is f.

    Run whole, the engine called the rate of the flow f switches approximate
    and the amount that flow fills exact. Stopped anywhere and resumed, it
    called both approximate. The stretch was labelled before the engine had
    noted what its own comparisons made approximate.
    """
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    x, z = cell.stock(thing, "x", U), cell.stock(thing, "z", U)
    rig = Waiting(thing=thing, x=x, z=z)
    start: dict[Any, Any] = {x: 2 * U, z: 0 * U, rig.f: False, rig.g: False}
    made = run(compose(cell, rig), label="rig", until=5 * T, start=start, waits_start_at_zero=True)
    result = made.execute() if stop is None else through_json(made, stop)
    for what in (rig.f, z, rig.g, rig.pay.total):
        assert isinstance(result.value(what), Approximate), what
    assert isinstance(result.rate(rig.pay), Approximate)
    assert isinstance(result.occurrences(rig.slow), Approximate)
    assert near(result.value(z)) == pytest.approx(5, abs=1e-9)
    assert told(result.value(rig.g)) is False


class Reset(Component):
    source = "A flag set at a located time and set again by a supplied signal. Invented."
    thing: Subject = role("thing")
    x: Stock = reads_amount(U)
    k = parameter(1 / T)
    off = signal(False, then=[(3 * T, True)])
    f = published(flag(on=thing))
    g = published(flag(on=thing))
    decay = flow(source=x, target=external("sink"), rate=k * x)
    low = event(when=x <= 1 * U, sets=[f.to(True)])
    reset = event(when=off, sets=[f.to(False)])
    late = event(after=held(off & ~f, 1 * T), sets=[g.to(True)])


def test_a_fact_written_exactly_is_exact_again() -> None:
    """f is set at ln 2, which is located, and set again at exactly 3 T by a signal.

    From 3 T it is false, exactly. The engine went on calling it
    approximate, and with it the wait that begins at 3 T and ends at 4 T.
    Before 3 T the wait's condition is false whatever f is, because the
    signal is.
    """
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    x = cell.stock(thing, "x", U)
    rig = Reset(thing=thing, x=x)
    start: dict[Any, Any] = {x: 2 * U, rig.f: False, rig.g: False}
    made = run(compose(cell, rig), label="reset", until=5 * T, start=start, waits_start_at_zero=True)
    for result in (made.execute(), through_json(made, Fraction(7, 2))):
        assert isinstance(result.value(rig.f, at=2 * T), Approximate) or result.start > 2 * T
        assert result.value(rig.f, at=4 * T) == Known(False)
        assert result.value(rig.f) == Known(False)
        assert result.occurrences(rig.late) == Known((4 * T,))
        assert result.value(rig.g) == Known(True)
    whole = made.execute()
    assert whole.value(rig.f, at=3 * T) == Known(False)
    assert isinstance(whole.value(rig.f, at=3 * T, before=True), Approximate)
    assert whole.occurrences(rig.reset) == Known((3 * T,))


class Turnover(Component):
    source = "An amount made at a steady rate and removed in proportion. Invented."
    R: Stock = reads_amount(U)
    k = parameter(Fraction(1, 2) / T)
    make = flow(source=external("gene"), target=R, rate=2 * U / T)
    remove = flow(source=R, target=external("gone"), rate=k * R)


class Halve(Component):
    source = "A control that halves the removal while a signal is on, and stops it otherwise. Invented."
    target: Flow = reads_flow(U / T)
    on = signal(False, then=[(1 * T, True)])
    damp = control(target=target, replace=when(on, target.baseline * Fraction(1, 2)))


def test_a_rate_that_a_control_replaces_outright_is_not_integrated() -> None:
    """Until 1 T the control replaces the removal by nothing, and R rises at exactly 2 U/T.

    The removal's own formula reads R, so the stretch was integrated and
    R(1 T) = 6 U was called approximate.
    """
    cell = Cell("cell")
    R = cell.stock(cell.subject("s", "s"), "R", U)
    rig = Turnover(R=R)
    start: dict[Any, Any] = {R: 4 * U}
    result = run(compose(cell, rig, Halve(target=rig.remove)), label="halve", until=3 * T, start=start).execute()
    assert result.value(R, at=1 * T) == Known(6 * U)
    assert near(result.value(R)) == pytest.approx(8 - 2 * exp(-0.5), rel=1e-8)


# ----- questions that do not apply ---------------------------------------------------------------


class Tank(Component):
    source = "A tank with one inflow. Invented."
    level: Stock = reads_amount(U)
    fill = flow(source=external("tap"), target=level, rate=2 * U / T, publish_total=True)


def test_a_question_that_does_not_apply_is_answered_and_does_not_crash() -> None:
    cell = Cell("cell")
    level = cell.stock(cell.subject("s", "s"), "level", U)
    rig = Tank(level=level)
    start: dict[Any, Any] = {level: 1 * U}
    result = run(compose(cell, rig), label="tank", until=4 * T, start=start).execute()
    assert result.transfers(rig.fill.total) == {}
    assert isinstance(result.unaccounted(rig.fill.total), Inapplicable)
    assert isinstance(result.charge_crossed("nowhere"), Inapplicable)
    assert result.unaccounted(level) == Known(0 * U)
    assert result.transfers(level) == {rig.fill.key: Known(8 * U)}
    with pytest.raises(ValueError, match="There is no history 3"):
        result.saved(history=3)

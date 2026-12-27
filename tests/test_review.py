"""What an independent review found, kept as tests.

A reviewer who had not written the engine ran it on models made to break it.
Each test here is one of those models, with the outcome the reviewer showed to
be right. The components are invented for the tests.
"""

from __future__ import annotations

import dataclasses
import time
from fractions import Fraction
from math import asin, exp, log

from typing import Any

import pytest

from cellmodel import (
    Alternatives,
    Answer,
    Approximate,
    Cell,
    Component,
    ExecutionRefused,
    Inapplicable,
    Known,
    PublishedFlag,
    Quantity,
    Run,
    Saved,
    Stock,
    Subject,
    T,
    U,
    Unknown,
    accurate,
    balance,
    choice,
    compose,
    cycle,
    event,
    external,
    first,
    flag,
    flow,
    form,
    function,
    held,
    law,
    left_edge,
    nothing,
    parameter,
    proportional,
    published,
    quantity,
    reads_amount,
    reads_flag,
    role,
    run,
    s,
    share,
    signal,
    spend,
    unknown,
    variable,
    when,
)
from cellmodel.result import Result
from examples.ch01_filament import cells
from examples.ch10_sharing import run as sharing
from examples.ch10_sharing.supply import Claimant
from examples.ch18_time import run as calcium


def times(answer: Answer[Any]) -> list[float]:
    assert isinstance(answer, (Known, Approximate)), answer
    return [float(q.value) for q in answer.value]


def near(answer: Answer[Any]) -> float:
    """The number in an exact or an approximate answer."""
    assert isinstance(answer, (Known, Approximate)), answer
    assert isinstance(answer.value, Quantity)
    return float(answer.value.value)


def codes(result: Result) -> list[str]:
    return [finding.code for finding in result.findings]


# ----- what nobody decided stays undecided ----------------------------------------------------


class Door(Component):
    source = "Invented."
    thing: Subject = role("thing")
    pool: Stock = reads_amount(U)
    door = published(flag(on=thing))
    feed = flow(source=external("tap"), target=pool, rate=1 * U / T)
    bell = signal(False, then=[(3 * T, True)])
    close = event(when=pool >= 5 * U, sets=[door.to(False)])
    open_ = event(when=bell, sets=[door.to(True)])


def door_run(start_pool: Any) -> tuple[Result, Door]:
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    pool = cell.stock(thing, "pool", U)
    door = Door(thing=thing, pool=pool)
    start = {pool: start_pool, door.door: True}
    return run(compose(cell, door), label="door", until=6 * T, start=start).execute(), door


def test_what_an_undecided_event_may_still_set_stays_unknown() -> None:
    """The pool was not measured, so nobody can say when the door closes.

    Another event opens the door at 3 T. The door is still not known after
    that, because the closing may come later. With the pool at 1 U it closes at
    4 T. With 6 U it closed at the start.
    """
    result, door = door_run(unknown("The pool was not measured."))
    assert result.status == "open"
    for at_time in (1, 3, 4, 6):
        assert isinstance(result.value(door.door, at_time * T), Unknown)
    low, low_door = door_run(1 * U)
    high, high_door = door_run(6 * U)
    assert low.value(low_door.door) == Known(False)
    assert high.value(high_door.door) == Known(True)


class Job(Component):
    source = "A job that needs something present for two seconds. Invented."
    job: Subject = role("job")
    present: PublishedFlag = reads_flag()
    done = published(flag(on=job))
    finish = event(after=held(present, 2 * s), sets=[done.to(True)])


class Supply(Component):
    source = "A continuous supply. Invented."
    level: Stock = reads_amount(U)
    fill = flow(source=external("tap"), target=level, rate=1 * U / s)


class Withdrawal(Component):
    source = "Withdraws the thing when the supply reaches 2 U. Invented."
    thing: Subject = role("thing")
    level: Stock = reads_amount(U)
    present = published(flag(on=thing))
    withdraw = event(when=(level >= 2 * U) & present, sets=[present.to(False)])


class InertLeak(Component):
    source = "A leak that is never opened. Invented."
    valve: Subject = role("valve")
    level: Stock = reads_amount(U)
    open_ = published(flag(on=valve))
    k = parameter(0.5 / s)
    leak = flow(source=level, target=external("drain"), rate=when(open_, k * level))


@pytest.mark.parametrize("with_leak", [False, True])
def test_a_rate_that_is_switched_off_does_not_decide_a_tie(with_leak: bool) -> None:
    """A two-second wait meets a withdrawal at exactly two seconds: nobody ranked them.

    A leak that stays shut all run changes no amount. It must not change the
    answer either, though its formula mentions the supply.
    """
    cell = Cell("cell")
    level = cell.stock(cell.subject("tank", "tank"), "level", U)
    withdrawal = Withdrawal(thing=cell.subject("thing", "thing"), level=level)
    job = Job(job=cell.subject("job", "job"), present=withdrawal.present)
    parts: list[Any] = [cell, job, Supply(level=level), withdrawal]
    start: dict[Any, Any] = {level: 0 * U, withdrawal.present: True, job.done: False}
    if with_leak:
        leak = InertLeak(valve=cell.subject("valve", "valve"), level=level)
        parts.append(leak)
        start[leak.open_] = False
    result = run(
        compose(*parts),
        label="tie",
        until=4 * s,
        start=start,
        waits_start_at_zero=True,
    ).execute()
    assert result.status == "open"
    assert [(f.code, f.at) for f in result.findings] == [("unsettled-order", 2 * s)]
    assert len(result.histories) == 2
    assert isinstance(result.value(job.done), Alternatives)
    assert result.occurrences(withdrawal.withdraw) == Known((2 * s,)), "the time is exact"
    assert result.value(level) == Known(4 * U)


def strict_pair(strict: bool) -> tuple[Result, Any]:
    class Pair(Component):
        source = "Invented."
        thing: Subject = role("thing")
        level: Stock = reads_amount(U)
        a_done = published(flag(on=thing))
        b_done = published(flag(on=thing))
        fill = flow(source=external("tap"), target=level, rate=1 * U / T)
        crossed = (level > 3 * U) if strict else (level >= 3 * U)
        a = event(when=crossed & ~b_done, sets=[a_done.to(True)])
        b = event(when=crossed & ~a_done, sets=[b_done.to(True)])

    cell = Cell("cell")
    subject = cell.subject("thing", "thing")
    level = cell.stock(subject, "water", U)
    pair = Pair(thing=subject, level=level)
    start: dict[Any, Any] = {level: 0 * U, pair.a_done: False, pair.b_done: False}
    return run(compose(cell, pair), label="pair", until=5 * T, start=start).execute(), pair


@pytest.mark.parametrize("strict", [False, True])
def test_two_events_that_defeat_each_other_are_left_open_on_either_comparison(strict: bool) -> None:
    result, pair = strict_pair(strict)
    assert result.status == "open"
    assert [(f.code, f.at) for f in result.findings] == [("unsettled-order", 3 * T)]
    histories = result.histories
    assert [[o.event for o in h.occurrences] for h in histories] == [["pair.a"], ["pair.b"]]
    assert isinstance(result.value(pair.a_done), Alternatives)


@pytest.mark.parametrize("strict", [False, True])
def test_a_repeating_event_on_a_threshold_acts_once_as_the_level_passes(strict: bool) -> None:
    class Tank(Component):
        source = "Invented."
        tank: Subject = role("tank")
        level: Stock = reads_amount(U)
        seen = published(flag(on=tank))
        fill = flow(source=external("tap"), target=level, rate=1 * U / T)
        passed = (level > 3 * U) if strict else (level >= 3 * U)
        note = event(when=passed, sets=[seen.to(True)], once=False)

    cell = Cell("cell")
    subject = cell.subject("tank", "tank")
    level = cell.stock(subject, "water", U)
    tank = Tank(tank=subject, level=level)
    result = run(
        compose(cell, tank), label="tank", until=5 * T, start={level: 0 * U, tank.seen: False}
    ).execute()
    assert result.status == "settled"
    assert result.occurrences(tank.note) == Known((3 * T,))
    assert result.value(level) == Known(5 * U)


class Three(Component):
    source = "Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    winner = published(choice(on=thing, one_of=["a", "b", "c", nothing]))
    a = event(when=go & winner.is_(nothing), sets=[winner.to("a")])
    b = event(when=go & winner.is_(nothing), sets=[winner.to("b")])
    c = event(when=go & winner.is_(nothing), sets=[winner.to("c")])


def test_every_unranked_pair_is_reported_and_no_label_contradicts_itself() -> None:
    cell = Cell("cell")
    three = Three(thing=cell.subject("thing", "thing"))
    base = run(compose(cell, three), label="three", until=2 * T, start={three.winner: nothing})
    result = base.execute()
    pairs = {frozenset(f.where[:2]) for f in result.findings if f.code == "unsettled-order"}
    assert pairs == {
        frozenset({"three.a", "three.b"}),
        frozenset({"three.a", "three.c"}),
        frozenset({"three.b", "three.c"}),
    }
    assert sorted(h.occurrences[0].event for h in result.histories) == ["three.a", "three.b", "three.c"]
    for history in result.histories:
        winner = history.occurrences[0].event
        claims = [claim.split(" acts before ") for claim in history.label.split("; ")]
        assert all(earlier == winner for earlier, _ in claims), history.label
    ranked = base.with_rules(first(three.c, then=three.a)).execute()
    assert sorted(h.occurrences[0].event for h in ranked.histories) == ["three.b", "three.c"]
    for history in ranked.histories:
        assert f"{history.occurrences[0].event} acts before" in history.label


class Trio(Component):
    source = "Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    p = published(flag(on=thing))
    q = published(flag(on=thing))
    done = published(flag(on=thing))
    a = event(when=go, sets=[p.to(True)])
    c = event(when=go, sets=[q.to(True)])
    b = event(when=go & ~(p & q), sets=[done.to(True)])


def test_two_events_that_defeat_a_third_only_together_leave_it_open() -> None:
    """Neither a nor c alone makes b's condition false. Together they do."""
    cell = Cell("cell")
    trio = Trio(thing=cell.subject("thing", "thing"))
    start = {trio.p: False, trio.q: False, trio.done: False}
    result = run(compose(cell, trio), label="trio", until=2 * T, start=start).execute()
    assert result.status == "open"
    assert codes(result) == ["unsettled-order"]
    assert isinstance(result.value(trio.done), Alternatives)
    assert result.value(trio.p) == Known(True) and result.value(trio.q) == Known(True)


class Switch(Component):
    source = "Invented."
    thing: Subject = role("thing")
    go = signal(False, then=[(1 * T, True)])
    fast = published(flag(on=thing))
    saw_slow = published(flag(on=thing))
    v = variable(U / T)
    quick = balance(v, 2 * U / T, during=fast)
    slow = balance(v, Fraction(1, 2) * U / T, during=~fast)
    shift = event(when=go, sets=[fast.to(True)])
    look = event(when=go & (v < 1 * U / T), sets=[saw_slow.to(True)])


def test_an_event_that_changes_which_balance_is_in_force_can_defeat_another() -> None:
    """One event reads a speed that a balance gives. The other changes which balance applies."""
    cell = Cell("cell")
    switch = Switch(thing=cell.subject("thing", "thing"))
    start = {switch.fast: False, switch.saw_slow: False}
    result = run(compose(cell, switch), label="switch", until=2 * T, start=start).execute()
    assert codes(result) == ["unsettled-order"]
    assert isinstance(result.value(switch.saw_slow), Alternatives)
    assert result.value(switch.fast) == Known(True)


# ----- sharing --------------------------------------------------------------------------------


class Burner(Component):
    source = "Invented."
    supply: Stock = reads_amount(U)
    work: Stock = reads_amount(U)
    burn = cycle(
        rate=when(supply > 0, 1 * U / T),
        per_cycle=[spend(3, supply), form(1, work)],
        publish_extent=True,
    )


class Pool(Component):
    source = "Invented."
    supply: Stock = reads_amount(U)
    sharing = share(supply, capacity=when(supply > 0, 2 * U / T), grant=proportional)


def test_a_policy_shares_what_is_drawn_from_its_stock() -> None:
    """The cycle spends 3 U of the pool for each unit of work. The pool allows 2 U/T."""
    cell = Cell("cell")
    supply = cell.stock(cell.subject("pool", "pool"), "material", U)
    work = cell.stock(cell.subject("w", "w"), "work", U)
    burner = Burner(supply=supply, work=work)
    result = run(
        compose(cell, burner, Pool(supply=supply)),
        label="cycle under a policy",
        until=1 * T,
        start={supply: 30 * U, work: 0 * U},
    ).execute()
    assert result.rate(burner.burn, 0 * T) == Known(Fraction(2, 3) * U / T)
    assert result.change(supply) == Known(-2 * U)


class Double(Component):
    source = "Invented. Uses one unit of each of two pooled stocks per unit of work."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    out: Stock = reads_amount(U)
    work = cycle(
        rate=4 * U / T, per_cycle=[spend(1, a), spend(1, b), form(1, out)], publish_extent=True
    )


class Single(Component):
    source = "Invented."
    supply: Stock = reads_amount(U)
    out: Stock = reads_amount(U)
    rate = parameter(4 * U / T)
    use = flow(source=supply, target=out, rate=rate, publish_total=True)


class PoolOf(Component):
    source = "Invented."
    supply: Stock = reads_amount(U)
    ceiling = parameter(2 * U / T)
    sharing = share(supply, capacity=ceiling, grant=proportional)


@pytest.mark.parametrize("name", ["only_b", "aa_b"])
def test_a_claimant_cut_by_two_policies_is_left_open_whatever_the_names(name: str) -> None:
    """Each policy alone gives a different grant. No author says how they settle together."""
    cell = Cell("cell")
    box = cell.subject("box", "box")
    a, b = cell.stock(box, "a", U), cell.stock(box, "b", U)
    o1, o2, o3 = (cell.stock(box, n, U) for n in ("o1", "o2", "o3"))
    double = Double(a=a, b=b, out=o1).named("zzz")
    on_a = Single(supply=a, out=o2).named("only_a")
    on_b = Single(supply=b, out=o3).named(name)
    pool_a, pool_b = PoolOf(supply=a).named("pool_a"), PoolOf(supply=b).named("pool_b")
    result = run(
        compose(cell, double, on_a, on_b, pool_a, pool_b),
        label="two pools",
        until=1 * T,
        start={a: 100 * U, b: 100 * U, o1: 0 * U, o2: 0 * U, o3: 0 * U},
        parameters={on_b.rate: 19 * U / T, pool_b.ceiling: 10 * U / T},
    ).execute()
    assert result.status == "open"
    assert codes(result) == ["joint-grant"]
    finding = result.findings[0]
    assert finding.where == ("zzz.work", "box.a", "box.b")
    for claimant in (double.work, on_a.use, on_b.use):
        assert isinstance(result.rate(claimant, 0 * T), Unknown)
    assert isinstance(result.value(a), Unknown) and isinstance(result.unaccounted(a), Unknown)


def test_one_policy_on_each_of_two_stocks_is_enough_when_neither_is_short() -> None:
    cell = Cell("cell")
    box = cell.subject("box", "box")
    a, b = cell.stock(box, "a", U), cell.stock(box, "b", U)
    out = cell.stock(box, "out", U)
    double = Double(a=a, b=b, out=out)
    pool_a, pool_b = PoolOf(supply=a).named("pool_a"), PoolOf(supply=b).named("pool_b")
    result = run(
        compose(cell, double, pool_a, pool_b),
        label="plenty",
        until=1 * T,
        start={a: 100 * U, b: 100 * U, out: 0 * U},
        parameters={pool_a.ceiling: 9 * U / T, pool_b.ceiling: 9 * U / T},
    ).execute()
    assert result.status == "settled"
    assert result.rate(double.work, 0 * T) == Known(4 * U / T)


@pytest.mark.parametrize("names", [("one", "two"), ("team.one", "team.two")])
def test_a_dot_in_a_component_name_hides_no_contested_stock(names: tuple[str, str]) -> None:
    cell = Cell("cell")
    supply = cell.stock(cell.subject("pool", "pool"), "material", U)
    w1 = cell.stock(cell.subject("a", "a"), "work", U)
    w2 = cell.stock(cell.subject("b", "b"), "work", U)
    c1 = Claimant(supply=supply, work=w1).named(names[0])
    c2 = Claimant(supply=supply, work=w2).named(names[1])
    result = run(
        compose(cell, c1, c2), label="x", until=1 * T, start={supply: 4 * U, w1: 0 * U, w2: 0 * U}
    ).execute()
    assert codes(result) == ["unshared-stock"]
    assert isinstance(result.value(supply), Unknown)


# ----- no amount goes below zero unnoticed ----------------------------------------------------


class Reversible(Component):
    source = "A reversible transfer written as one signed rate. Invented."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    net = flow(source=a, target=b, rate=-1 * U / T, publish_total=True)


class Sink(Component):
    source = "Invented."
    a: Stock = reads_amount(U)
    leak = law(of=a, rate=-1 * U / T)


def test_a_flow_running_backwards_cannot_empty_its_target_unnoticed() -> None:
    cell = Cell("cell")
    box = cell.subject("box", "box")
    a, b = cell.stock(box, "a", U), cell.stock(box, "b", U)
    reversible = Reversible(a=a, b=b)
    result = run(
        compose(cell, reversible), label="rev", until=3 * T, start={a: 0 * U, b: 2 * U}
    ).execute()
    assert [(f.code, f.at, f.where) for f in result.findings] == [
        ("overdrawn-stock", 2 * T, ("box.b", "reversible.net"))
    ]
    assert result.value(b, 2 * T, before=True) == Known(0 * U)
    assert isinstance(result.value(b), Unknown) and isinstance(result.value(a), Unknown)


def test_a_law_cannot_take_an_amount_below_zero_unnoticed() -> None:
    cell = Cell("cell")
    a = cell.stock(cell.subject("box", "box"), "a", U)
    result = run(compose(cell, Sink(a=a)), label="sink", until=3 * T, start={a: 2 * U}).execute()
    assert [(f.code, f.at) for f in result.findings] == [("overdrawn-stock", 2 * T)]
    assert isinstance(result.value(a), Unknown)


def test_a_held_rate_that_empties_its_source_says_what_a_held_rate_needs() -> None:
    fine = sharing.four_proportional.sensed(every=1 * T).execute()
    assert fine.status == "settled"
    short = sharing.four_proportional.sensed(every=Fraction(3, 4) * T).execute()
    assert [(f.code, f.at) for f in short.findings] == [("overdrawn-stock", 2 * T)]
    finding = short.findings[0]
    assert "held until the next sensing instant" in finding.because
    assert "sensing instant at or before" in finding.needed


class Drain(Component):
    source = "Invented."
    level: Stock = reads_amount(U)
    spilled: Stock = reads_amount(U)
    out = flow(source=level, target=spilled, rate=1 * U / T, publish_total=True)


class Relax(Component):
    source = "Invented. An unrelated first-order exchange."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    k = parameter(0.5 / T)
    go = flow(source=a, target=b, rate=k * a)


def test_the_rate_of_a_flow_the_engine_stopped_is_unknown_all_through_a_stretch() -> None:
    cell = Cell("cell")
    tank = cell.subject("tank", "tank")
    level, spilled = cell.stock(tank, "water", U), cell.stock(tank, "spilled", U)
    a, b = cell.stock(tank, "a", U), cell.stock(tank, "b", U)
    drain, relax = Drain(level=level, spilled=spilled), Relax(a=a, b=b)
    result = run(
        compose(cell, drain, relax),
        label="drain",
        until=4 * T,
        start={level: 2 * U, spilled: 0 * U, a: 4 * U, b: 0 * U},
    ).execute()
    assert [(f.code, f.at) for f in result.findings] == [("overdrawn-stock", 2 * T)]
    for at_time in (2, Fraction(5, 2), 3, 4):
        assert isinstance(result.rate(drain.out, at_time * T), Unknown), at_time
    assert near(result.value(a)) == pytest.approx(4 * exp(-2), rel=1e-8), "the exchange carries on"


class Emptying(Component):
    source = "Invented."
    thing: Subject = role("thing")
    level: Stock = reads_amount(U)
    spilled: Stock = reads_amount(U)
    empty = published(flag(on=thing))
    out = flow(source=level, target=spilled, rate=when(~empty, 1 * U / T), publish_total=True)
    stop = event(when=level <= 0 * U, sets=[empty.to(True)])


@pytest.mark.parametrize("with_relax", [False, True])
def test_an_exact_threshold_stays_exact_beside_unrelated_integration(with_relax: bool) -> None:
    cell = Cell("cell")
    tank = cell.subject("tank", "tank")
    level, spilled = cell.stock(tank, "water", U), cell.stock(tank, "spilled", U)
    a, b = cell.stock(tank, "a", U), cell.stock(tank, "b", U)
    emptying = Emptying(thing=tank, level=level, spilled=spilled)
    parts: list[Any] = [cell, emptying] + ([Relax(a=a, b=b)] if with_relax else [])
    start: dict[Any, Any] = {
        level: 2 * U,
        spilled: 0 * U,
        a: 4 * U,
        b: 0 * U,
        emptying.empty: False,
    }
    result = run(compose(*parts), label="drain", until=4 * T, start=start).execute()
    assert result.status == "settled"
    assert result.occurrences(emptying.stop) == Known((2 * T,))
    assert result.value(level) == Known(0 * U)
    assert result.value(spilled) == Known(2 * U)
    assert result.unaccounted(level) == Known(0 * U)


# ----- a threshold is found wherever it lies --------------------------------------------------


@function(units_of="level")
def ramp(level: Quantity) -> Quantity:
    """Zero up to 2 U, then the excess."""
    return level * 0 if level.value <= 2 else level - 2 * U


def kinked(other_signal_at: Fraction | int) -> tuple[Run, Any]:
    class Tank(Component):
        source = "Invented."
        thing: Subject = role("thing")
        level: Stock = reads_amount(U)
        rang = published(flag(on=thing))
        unrelated = signal(False, then=[(other_signal_at * T, True)])
        fill = flow(source=external("tap"), target=level, rate=1 * U / T)
        ring = event(when=ramp.of(level) >= 1 * U, sets=[rang.to(True)])

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    level = cell.stock(thing, "level", U)
    tank = Tank(thing=thing, level=level)
    return run(
        compose(cell, tank), label="kink", until=6 * T, start={level: 0 * U, tank.rang: False}
    ), tank


@pytest.mark.parametrize("other", [10, 4, Fraction(9, 2)])
def test_a_condition_through_a_function_is_searched_and_says_so(other: Fraction | int) -> None:
    """The function is flat, then rises. The event acts at 3 T, whatever else is scheduled."""
    described, tank = kinked(other)
    result = described.execute()
    rings = result.occurrences(tank.ring)
    assert isinstance(rings, Approximate) and "search" in rings.method
    assert times(rings) == pytest.approx([3.0], abs=1e-9)
    rang = result.value(tank.rang, Fraction(7, 2) * T)
    assert isinstance(rang, Approximate) and rang.value is True


def test_a_searched_event_is_the_same_after_a_stop() -> None:
    described, tank = kinked(10)
    part = described.execute(until=Fraction(7, 2) * T)
    resumed = described.resume(Saved.from_json(part.saved().to_json()))
    rings = resumed.occurrences(tank.ring)
    assert isinstance(rings, Approximate) and "search" in rings.method, "the method is carried"
    assert times(rings) == pytest.approx([3.0], abs=1e-9)


class Product(Component):
    source = "Invented."
    thing: Subject = role("thing")
    x: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    rang = published(flag(on=thing))
    move = flow(source=y, target=x, rate=when(y > 0 * U, 1 * U / T))
    ring = event(when=x * y >= Fraction("24.9999") * U * U, sets=[rang.to(True)])


def test_a_product_that_passes_its_threshold_only_briefly_is_found() -> None:
    """x*y peaks at 25 U² and is above 24.9999 U² for a fiftieth of a T."""
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    x, y = cell.stock(thing, "x", U), cell.stock(thing, "y", U)
    pair = Product(thing=thing, x=x, y=y)
    result = run(
        compose(cell, pair),
        label="pair",
        until=12 * T,
        start={x: Fraction("0.07") * U, y: Fraction("9.93") * U, pair.rang: False},
    ).execute()
    rings = result.occurrences(pair.ring)
    assert isinstance(rings, Approximate)
    assert times(rings) == pytest.approx([4.92], abs=1e-6)


def cart(accelerating: bool, other_at: Fraction | int) -> tuple[Result, Any]:
    class Cart(Component):
        source = "Invented."
        thing: Subject = role("thing")
        x = quantity(on=thing, unit=U, published=True)
        v = quantity(on=thing, unit=U, published=True)
        k = parameter(1 / T)
        gone = published(flag(on=thing))
        away = published(flag(on=thing))
        unrelated = signal(False, then=[(other_at * T, True)])
        move = law(of=x, rate=(k * v) if accelerating else (1 * U / T))
        push = law(of=v, rate=1 * U / T)
        left = event(when=x > 0 * U, sets=[gone.to(True)])
        settled = event(after=held(x > 0 * U, 1 * T), sets=[away.to(True)])

    cell = Cell("cell")
    made = Cart(thing=cell.subject("thing", "thing"))
    start: dict[Any, Any] = {made.x: 0 * U, made.v: 0 * U, made.gone: False, made.away: False}
    return run(compose(cell, made), label="cart", until=4 * T, start=start).execute(), made


@pytest.mark.parametrize("accelerating", [False, True])
@pytest.mark.parametrize("other", [10, Fraction(5, 2)])
def test_a_strict_comparison_that_begins_to_hold_from_rest_is_noticed_at_once(
    accelerating: bool, other: Fraction | int
) -> None:
    """From rest, x = t²/2 is above zero for every later time, though its slope starts at zero."""
    result, made = cart(accelerating, other)
    assert times(result.occurrences(made.left)) == [0.0]
    assert times(result.occurrences(made.settled)) == [1.0]
    gone = result.value(made.gone, 1 * T)
    assert isinstance(gone, (Known, Approximate)) and gone.value is True


@pytest.mark.parametrize("c", ["0.9", "0.999", "0.999999"])
def test_a_brief_excursion_inside_numerical_integration_is_found(c: str) -> None:
    """x = sin t peaks at exactly 1 U. For any c below 1 the event acts once, before the peak."""
    level = Fraction(c)

    class Oscillator(Component):
        source = "Invented."
        thing: Subject = role("thing")
        x = quantity(on=thing, unit=U, published=True)
        v = quantity(on=thing, unit=U, published=True)
        k = parameter(1 / T)
        rang = published(flag(on=thing))
        move = law(of=x, rate=k * v)
        pull = law(of=v, rate=-(k * x))
        ring = event(when=x >= level * U, sets=[rang.to(True)])

    cell = Cell("cell")
    osc = Oscillator(thing=cell.subject("thing", "thing"))
    result = run(
        compose(cell, osc),
        label="osc",
        until=3 * T,
        start={osc.x: 0 * U, osc.v: 1 * U, osc.rang: False},
    ).execute()
    rings = result.occurrences(osc.ring)
    assert isinstance(rings, Approximate)
    assert times(rings) == pytest.approx([asin(float(level))], abs=1e-6)
    asked = result.first_time(osc.x >= level * U)
    assert isinstance(asked, Approximate)
    assert near(asked) == pytest.approx(asin(float(level)), abs=1e-6)


def slow_alarm(c: Fraction) -> tuple[Run, Any]:
    class Alarm(Component):
        source = "Invented."
        watcher: Subject = role("watcher")
        level: Stock = reads_amount(U)
        raised = published(flag(on=watcher))
        ring = event(when=level >= c * U, sets=[raised.to(True)])

    extra = Cell("extra")
    alarm = Alarm(watcher=extra.subject("W", "watcher"), level=calcium.S)
    described = calcium.edited.changing({alarm.raised: False}, label="alarm").with_model(
        compose(calcium.patch, calcium.pump, calcium.back, extra, alarm), label="alarm"
    )
    return dataclasses.replace(described, until=25 * T), alarm


@pytest.mark.parametrize("c", ["3.9", "3.999", "3.9999"])
def test_an_amount_that_nears_its_threshold_slowly_still_crosses_it(c: str) -> None:
    """S rises toward 4 U. Close to the plateau the crossing is slow, and must still be found."""
    described, alarm = slow_alarm(Fraction(c))
    began = time.perf_counter()
    result = described.execute()
    assert time.perf_counter() - began < 5
    assert result.status == "settled"
    expected = 2 * log(2 / (4 - float(c)))
    # The tolerance is on amounts. Where the amount is nearly level, the time is less sure.
    assert times(result.occurrences(alarm.ring)) == pytest.approx([expected], abs=1e-4)


@pytest.mark.parametrize("power", [0, -6, -15])
def test_the_tolerance_means_the_same_whatever_the_size_of_the_unit(power: int) -> None:
    scale = Fraction(10) ** power

    class Patch(Component):
        source = "Chapter 18's transfers with the pump on, in rescaled units. Invented."
        thing: Subject = role("thing")
        C: Stock = reads_amount(U)
        S: Stock = reads_amount(U)
        v = parameter(2 * scale * U / T)
        half = parameter(Fraction(1, 2) / T)
        rang = published(flag(on=thing))
        pump = flow(source=C, target=S, rate=v, publish_total=True)
        back = flow(source=S, target=C, rate=half * S, publish_total=True)
        ring = event(when=S >= 3 * scale * U, sets=[rang.to(True)])

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    C, S = cell.stock(thing, "C", U), cell.stock(thing, "S", U)
    patch = Patch(thing=thing, C=C, S=S)
    result = run(
        compose(cell, patch),
        label="patch",
        until=3 * T,
        start={C: 8 * scale * U, S: 2 * scale * U, patch.rang: False},
    ).execute()
    answer = result.value(S)
    assert isinstance(answer, Approximate) and isinstance(answer.value, Quantity)
    found = float(answer.value.value / scale)
    truth = 4 - 2 * exp(-1.5)
    assert abs(found - truth) / truth < 1e-9
    assert times(result.occurrences(patch.ring)) == pytest.approx([2 * log(2)], abs=1e-8)


# ----- an answer says what it is --------------------------------------------------------------


class Decay(Component):
    source = "Invented."
    S: Stock = reads_amount(U)
    X: Stock = reads_amount(U)
    on = signal(True, then=[(1 * T, False)])
    k = parameter(1 / T)
    decay = flow(source=S, target=external("sink"), rate=when(on, k * S))
    fill = flow(source=external("feed"), target=X, rate=when(~on, k * S), publish_total=True)


class Watcher(Component):
    source = "Invented."
    watcher: Subject = role("watcher")
    S: Stock = reads_amount(U)
    X: Stock = reads_amount(U)
    rang = published(flag(on=watcher))
    ring = event(when=X >= S * 0.5, sets=[rang.to(True)])


def test_what_is_computed_from_an_integrated_amount_is_approximate() -> None:
    """S decays for 1 T and is then constant at about 2/e. X fills at a rate that reads S.

    X moves in a straight line, at an exact time, and is still approximate:
    its rate came out of the integrator.
    """
    cell = Cell("cell")
    box = cell.subject("box", "box")
    S, X = cell.stock(box, "S", U), cell.stock(box, "X", U)
    decay = Decay(S=S, X=X)
    watcher = Watcher(watcher=cell.subject("w", "watcher"), S=S, X=X)
    result = run(
        compose(cell, decay, watcher),
        label="decay",
        until=2 * T,
        start={S: 2 * U, X: 0 * U, watcher.rang: False},
    ).execute()
    for answer in (
        result.value(S, 1 * T),
        result.value(X),
        result.value("decay.fill.total"),
        result.rate(decay.fill, Fraction(3, 2) * T),
        result.occurrences(watcher.ring),
        result.value(watcher.rang),
        result.first_time(X >= S * 0.5),
        result.unaccounted(X),
    ):
        assert isinstance(answer, Approximate), answer
    assert near(result.value(X)) == pytest.approx(2 / exp(1), rel=1e-8)
    assert times(result.occurrences(watcher.ring)) == pytest.approx([1.5], abs=1e-9)
    assert result.value(X, 1 * T) == Known(0 * U), "before the rate turned on, nothing was approximate"
    assert result.rate(decay.fill, Fraction(1, 2) * T) == Known(0 * U / T)


class Tank(Component):
    source = "Invented."
    level: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    fill = flow(source=external("tap"), target=level, rate=1 * U / T)
    fill2 = flow(source=external("tap2"), target=other, rate=1 * U / T)


def test_first_time_on_a_strict_comparison_and_on_a_product() -> None:
    cell = Cell("cell")
    subject = cell.subject("tank", "tank")
    level, other = cell.stock(subject, "water", U), cell.stock(subject, "other", U)
    tank = Tank(level=level, other=other)
    result = run(
        compose(cell, tank), label="tank", until=5 * T, start={level: 0 * U, other: 1 * U}
    ).execute()
    assert result.first_time(level >= 3 * U) == Known(3 * T)
    assert result.first_time(level > 3 * U) == Known(3 * T), "the instant from which it holds"
    assert result.first_time(level > 5 * U) == Known(nothing)
    assert result.first_time((level >= 3 * U) & (other >= 5 * U)) == Known(4 * T)
    # level * other is t(t + 1): 2 U² at 1 T, 6 U² at 2 T, 12 U² at 3 T, and at most 30 U².
    for square, expected in ((2, 1.0), (6, 2.0), (12, 3.0)):
        asked = result.first_time(level * other >= square * U * U)
        assert isinstance(asked, Approximate) and "search" in asked.method
        assert "integration" not in asked.method, "nothing in this run was integrated"
        assert near(asked) == pytest.approx(expected, abs=1e-9)
    never = result.first_time(level * other >= 31 * U * U)
    assert isinstance(never, Approximate) and never.value == nothing


def test_the_opening_rate_is_the_rate_at_the_instant_itself() -> None:
    """S is exactly 2 U at the start and half of it returns per T: exactly 1 U/T."""
    result = calcium.edited.execute()
    assert result.rate(calcium.back.back, 0 * T) == Known(1 * U / T)


def test_a_rate_under_a_fixed_numerical_step_is_approximate() -> None:
    stepped = calcium.edited.solved_by(left_edge(Fraction(1, 4) * T)).execute()
    for at_time in (1, 2, 3):
        assert isinstance(stepped.rate(calcium.back.back, at_time * T), Approximate)


class Paid(Component):
    source = "Invented."
    job: Subject = role("job")
    present: PublishedFlag = reads_flag()
    reward: Stock = reads_amount(U)
    done = published(flag(on=job))
    finish = event(after=held(present, 2 * s), sets=[done.to(True)])
    pay = flow(
        source=external("purse"), target=reward, rate=when(done, 1 * U / s), publish_total=True
    )


class Timed(Component):
    source = "Invented."
    thing: Subject = role("thing")
    present = published(flag(on=thing))
    timer = signal(False, then=[(2 * s, True)])
    withdraw = event(when=timer & present, sets=[present.to(False)])


def test_a_change_is_taken_inside_each_history() -> None:
    """Two histories: the reward goes from 5 U to 7 U, or stays at 5 U."""
    cell = Cell("cell")
    reward = cell.stock(cell.subject("purse", "purse"), "reward", U)
    timed = Timed(thing=cell.subject("thing", "thing"))
    paid = Paid(job=cell.subject("job", "job"), present=timed.present, reward=reward)
    result = run(
        compose(cell, paid, timed),
        label="tie",
        until=4 * s,
        start={timed.present: True, paid.done: False, reward: 5 * U},
        waits_start_at_zero=True,
    ).execute()
    assert len(result.histories) == 2
    answers: list[Answer[Any]] = [result.change(reward), result.transfers(reward)["paid.pay"]]
    for answer in answers:
        assert isinstance(answer, Alternatives)
        assert sorted(near(a) for _, a in answer.outcomes) == [0, 2]
    assert result.unaccounted(reward) == Known(0 * U), "every history balances"


# ----- stopping and going on ------------------------------------------------------------------


def through_json(described: Run, stop: Quantity) -> Result:
    part = described.execute(until=stop)
    return described.resume(Saved.from_json(part.saved().to_json()))


class Flicker(Component):
    source = "Invented."
    lamp: Subject = role("lamp")
    lit = published(flag(on=lamp))
    on = event(when=~lit, sets=[lit.to(True)], once=False)
    off = event(when=lit, sets=[lit.to(False)], once=False)


def open_runs() -> list[tuple[str, Run, Quantity, Any]]:
    cell = Cell("cell")
    tank = cell.subject("tank", "tank")
    level, spilled = cell.stock(tank, "water", U), cell.stock(tank, "spilled", U)
    drain = run(
        compose(cell, Drain(level=level, spilled=spilled)),
        label="drain",
        until=4 * T,
        start={level: 2 * U, spilled: 0 * U},
    )
    lamps = Cell("cell")
    flicker = Flicker(lamp=lamps.subject("lamp", "lamp"))
    endless = run(compose(lamps, flicker), label="flicker", until=2 * T, start={flicker.lit: False})
    bound = run(
        cells.model,
        label="adducin already bound",
        until=3 * T,
        start={
            cells.actin_in_F: 4 * U,
            cells.actin_in_L: 4 * U,
            cells.skeleton.partner: cells.F,
            cells.skeleton.bound: True,
            cells.skeleton.capped: False,
        },
    )
    unmeasured = cells.cell_1.changing(
        {cells.skeleton.bound: unknown("not measured")}, label="bound unknown"
    )
    return [
        ("overdrawn-stock", drain, 3 * T, level),
        ("no-stable-state", endless, 1 * T, flicker.lit),
        ("missing-history", bound, 1 * T, cells.skeleton.capped),
        ("depends-on-unknown", unmeasured, 1 * T, cells.skeleton.capped),
    ]


@pytest.mark.parametrize("case", open_runs(), ids=lambda case: case[0])
def test_an_open_run_is_still_open_after_a_stop(case: tuple[str, Run, Quantity, Any]) -> None:
    """A finding belongs to the history. Saving and resuming does not settle it."""
    code, described, stop, fact = case
    whole = described.execute()
    resumed = through_json(described, stop)
    assert whole.status == "open" and resumed.status == "open"
    assert code in codes(whole)
    assert codes(resumed) == codes(whole)
    assert isinstance(resumed.value(fact), Unknown)
    assert "status: open" in resumed.render()


def test_the_earlier_side_of_a_checkpoint_belongs_to_the_result_that_was_saved() -> None:
    """Capping happens at 2 T. Just before it, the filament was not capped."""
    part = cells.cell_1.execute(until=2 * T)
    assert part.value(cells.skeleton.capped, 2 * T, before=True) == Known(False)
    resumed = cells.cell_1.resume(Saved.from_json(part.saved().to_json()))
    asked = resumed.value(cells.skeleton.capped, 2 * T, before=True)
    assert isinstance(asked, Inapplicable)
    assert "already settled" in asked.reason
    assert resumed.value(cells.skeleton.capped, 2 * T) == Known(True)


def test_a_saved_state_is_resumed_only_under_the_parameters_it_was_written_under() -> None:
    saved = Saved.from_json(calcium.rate_two.execute(until=1 * T).saved().to_json())
    with pytest.raises(ValueError, match="other parameters: pumplaw.v was 2 U/T and is now 1 U/T"):
        calcium.rate_one.resume(saved)
    same = calcium.rate_two.resume(saved)
    whole = calcium.rate_two.execute()
    assert near(same.value(calcium.S_)) == pytest.approx(near(whole.value(calcium.S_)), rel=1e-8)


class Valve(Component):
    source = "Invented."
    thing: Subject = role("thing")
    level: Stock = reads_amount(U)
    shut = published(flag(on=thing))
    k = parameter(1 / T)
    leak = flow(source=level, target=external("drain"), rate=when(~shut, k * level))
    close = event(when=level <= 1 * U, sets=[shut.to(True)])


def valve_run() -> tuple[Run, Stock, Valve]:
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    level = cell.stock(thing, "level", U)
    valve = Valve(thing=thing, level=level)
    described = run(
        compose(cell, valve), label="valve", until=2 * T, start={level: 2 * U, valve.shut: False}
    )
    return described, level, valve


def test_under_a_numerical_step_an_event_changes_the_rates_at_once() -> None:
    """The valve shuts between two steps. The leak stops there, not at the next step."""
    described, level, valve = valve_run()
    stepped = described.solved_by(left_edge(Fraction(1, 4) * T)).execute()
    shut = times(stepped.occurrences(valve.close))
    assert len(shut) == 1 and 0.5 < shut[0] < 1
    assert near(stepped.value(level)) == pytest.approx(1.0, abs=1e-9), "nothing leaks once shut"


@pytest.mark.parametrize("stop", [Fraction(3, 16), Fraction(5, 8), Fraction(9, 10), Fraction(3, 2)])
def test_under_a_numerical_step_a_stop_changes_nothing(stop: Fraction) -> None:
    """A stop is an instant at which nothing changed, so nothing is sensed there."""
    described, level, valve = valve_run()
    stepped = described.solved_by(left_edge(Fraction(1, 4) * T))
    whole = stepped.execute()
    resumed = through_json(stepped, stop * T)
    assert near(resumed.value(level)) == near(whole.value(level))
    assert times(resumed.occurrences(valve.close)) == times(whole.occurrences(valve.close))


# ----- what is refused ------------------------------------------------------------------------


def test_a_law_that_ends_on_a_strict_comparison_ends_at_the_boundary() -> None:
    def mover(strict: bool) -> tuple[Result, Any]:
        class Mover(Component):
            source = "Invented."
            thing: Subject = role("thing")
            x = quantity(on=thing, unit=U, published=True)
            go = law(of=x, rate=1 * U / T, until=(x > 3 * U) if strict else (x >= 3 * U))

        cell = Cell("cell")
        made = Mover(thing=cell.subject("thing", "thing"))
        return run(compose(cell, made), label="mover", until=5 * T, start={made.x: 0 * U}).execute(), made

    for strict in (False, True):
        result, made = mover(strict)
        assert result.status == "settled", strict
        assert result.value(made.x) == Known(3 * U)
        assert isinstance(result.rate(made.go, 4 * T), Inapplicable)


def test_a_wait_of_less_than_no_time_is_refused() -> None:
    class Rig(Component):
        source = "Invented."
        thing: Subject = role("thing")
        sw = signal(True)
        done = published(flag(on=thing))
        wait = event(after=held(sw, -1 * T), sets=[done.to(True)])

    cell = Cell("cell")
    rig = Rig(thing=cell.subject("thing", "thing"))
    described = run(
        compose(cell, rig), label="rig", until=2 * T, start={rig.done: False}, waits_start_at_zero=True
    )
    with pytest.raises(ExecutionRefused) as refused:
        described.execute()
    assert [d.code for d in refused.value.findings] == ["negative-wait"]


def test_a_supplied_change_before_the_start_is_refused() -> None:
    class Rig(Component):
        source = "Invented."
        thing: Subject = role("thing")
        sw = signal(False, then=[(-1 * T, True)])
        done = published(flag(on=thing))
        act = event(when=sw, sets=[done.to(True)])

    cell = Cell("cell")
    rig = Rig(thing=cell.subject("thing", "thing"))
    described = run(compose(cell, rig), label="rig", until=2 * T, start={rig.done: False})
    with pytest.raises(ExecutionRefused) as refused:
        described.execute()
    assert [d.code for d in refused.value.findings] == ["before-the-start"]


@pytest.mark.parametrize("tolerance", [0, -1, 1, 10])
def test_a_tolerance_outside_zero_to_one_is_refused(tolerance: int) -> None:
    with pytest.raises(ValueError, match="between zero and one"):
        accurate(tolerance)

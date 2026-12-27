"""How a contribution is interpreted (chapter 21), on small purpose-built models.

Each test states one promise of the proposed default and checks it by running
a model. The components here are invented for the tests.
"""

from __future__ import annotations

import dataclasses
from fractions import Fraction
from math import exp, log

import pytest

from cellmodel import (
    Alternatives,
    Approximate,
    Cell,
    Component,
    ExecutionRefused,
    ExecutionUnavailable,
    Interrupt,
    Known,
    PublishedFlag,
    Quantity,
    Run,
    Stock,
    Subject,
    T,
    U,
    Unknown,
    at,
    before,
    compose,
    event,
    external,
    first,
    flag,
    flow,
    held,
    nothing,
    published,
    reads_amount,
    reads_flag,
    role,
    run,
    s,
    signal,
    unknown,
    when,
)
from examples.ch01_filament import cells
from examples.ch17_marker import run as marker
from examples.ch18_time import run as calcium
from tests.helpers import about


# ----- reading is not acting ----------------------------------------------------------------


def test_a_report_inside_an_interval_confers_no_opportunity_to_act() -> None:
    quiet = marker.first_start.execute()
    watched = dataclasses.replace(
        marker.first_start,
        observations=tuple(
            at(Fraction(k, 8) * T, cells.actin_in_F, marker.marker.holder) for k in range(25)
        ),
    ).execute()
    assert watched.history().occurrences == quiet.history().occurrences
    for fact in (cells.actin_in_F, cells.actin_in_L, marker.marker.holder):
        assert watched.value(fact) == quiet.value(fact)


def test_a_threshold_between_two_reports_is_still_found() -> None:
    """Sampling only at 1 and 3 misses the interval when both tests hold. The engine does not."""
    result = marker.first_start.execute()
    assert [o.at for o in marker.first_start.observations if o.at] == [1 * T, 3 * T]
    assert result.occurrences(marker.marker.attach) == Known((1.5 * T,))


def test_the_earlier_side_of_an_instant_can_be_requested() -> None:
    result = cells.cell_1.execute()
    assert result.value(cells.skeleton.capped, 2 * T) == Known(True)
    assert result.value(cells.skeleton.capped, 2 * T, before=True) == Known(False)
    asked = dataclasses.replace(
        cells.cell_1, observations=(before(2 * T, cells.skeleton.capped),)
    ).execute()
    (reported,) = asked.observations()
    assert reported.side == "before" and reported.answer == Known(False)


def test_the_supplied_state_differs_from_the_first_settled_report() -> None:
    """In cell 2 adducin binds at the opening. The supplied start still says unbound."""
    result = cells.cell_2.execute()
    assert result.value(cells.skeleton.bound, 0 * T, before=True) == Known(False)
    assert result.value(cells.skeleton.bound, 0 * T) == Known(True)


# ----- thresholds ------------------------------------------------------------------------------


class Tank(Component):
    source = "A tank filling at a constant rate. Invented for the tests."

    tank: Subject = role("tank")
    level: Stock = reads_amount(U)

    reached = published(flag(on=tank))
    passed = published(flag(on=tank))

    fill = flow(source=external("tap"), target=level, rate=1 * U / T)
    reach = event(when=level >= 3 * U, sets=[reached.to(True)], record_time=True)
    go_past = event(when=level > 3 * U, sets=[passed.to(True)], record_time=True)


def _tank() -> tuple[Cell, Subject, Stock]:
    cell = Cell("cell")
    subject = cell.subject("tank", "tank")
    return cell, subject, cell.stock(subject, "water", U)


def test_equality_counts_and_a_strict_comparison_acts_at_the_same_instant() -> None:
    cell, subject, level = _tank()
    tank = Tank(tank=subject, level=level)
    result = run(
        compose(cell, tank),
        label="tank",
        until=5 * T,
        start={level: 0 * U, tank.reached: False, tank.passed: False},
    ).execute()
    assert result.occurrences(tank.reach) == Known((3 * T,))
    assert result.occurrences(tank.go_past) == Known((3 * T,))
    assert result.value(level) == Known(5 * U)


def test_a_threshold_is_located_inside_numerical_integration() -> None:
    class Alarm(Component):
        watcher: Subject = role("watcher")
        level: Stock = reads_amount(U)

        raised = published(flag(on=watcher))
        ring = event(when=level >= 3 * U, sets=[raised.to(True)])

    extra = Cell("extra")
    alarm = Alarm(watcher=extra.subject("W", "watcher"), level=calcium.S)
    edited = calcium.edited.changing(
        {alarm.raised: False}, label="calcium with an alarm at 3 U"
    ).with_model(
        compose(calcium.patch, calcium.pump, calcium.back, extra, alarm),
        label="calcium with an alarm at 3 U",
    )
    result = edited.execute()
    rang = result.occurrences(alarm.ring)
    assert isinstance(rang, Approximate), "S = 4 − 2 exp(−t/2) reaches 3 at t = 2 ln 2"
    assert isinstance(rang.value, tuple) and len(rang.value) == 1
    assert abs(float(rang.value[0].value) - 2 * log(2)) < 1e-7
    # The alarm's condition was followed numerically, so its flag is approximate too.
    before_it, after_it = result.value(alarm.raised, 1.3 * T), result.value(alarm.raised, 1.5 * T)
    assert isinstance(before_it, Approximate) and before_it.value is False
    assert isinstance(after_it, Approximate) and after_it.value is True
    assert result.value(alarm.raised, 0 * T) == Known(False), "the supplied start is exact"
    # Locating the alarm leaves the calcium history unchanged.
    assert about(result.value(calcium.S), 6) == about(calcium.edited.execute().value(calcium.S), 6)


# ----- waits ---------------------------------------------------------------------------------------


def _waiter(policy: Interrupt) -> type[Component]:
    class Waiter(Component):
        source = "A wait of 2 T whose condition breaks from 1 T to 1½ T. Invented."

        thing: Subject = role("thing")

        ready = signal(True, then=[(1 * T, False), (1.5 * T, True)])
        done = published(flag(on=thing))
        finish = event(after=held(ready, 2 * T, on_interrupt=policy), sets=[done.to(True)])

    return Waiter


@pytest.mark.parametrize(
    ("policy", "finished"),
    [(Interrupt.RESET, 3.5), (Interrupt.PAUSE, 2.5), (Interrupt.CANCEL, None)],
)
def test_what_an_interruption_does_to_a_wait(policy: Interrupt, finished: float | None) -> None:
    cell = Cell("cell")
    waiter = _waiter(policy)(thing=cell.subject("thing", "thing"))
    result = run(
        compose(cell, waiter),
        label=f"interrupt {policy.name}",
        until=5 * T,
        start={waiter.done: False},  # type: ignore[attr-defined]
        waits_start_at_zero=True,
    ).execute()
    expected = () if finished is None else (finished * T,)
    assert result.occurrences(waiter.finish) == Known(expected)  # type: ignore[attr-defined]
    cancelled = [o for o in result.history().occurrences if o.cancelled]
    assert [o.time for o in cancelled] == ([1] if policy is Interrupt.CANCEL else [])


def _bound_at_the_start(elapsed: Quantity | None = None) -> Run:
    return run(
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
        elapsed=None if elapsed is None else {cells.skeleton.cap: elapsed},
    )


def test_a_wait_already_counting_needs_its_age() -> None:
    """A saved cell with bound adducin and no binding age. A missing age is not zero."""
    result = _bound_at_the_start().execute()
    assert [f.code for f in result.findings] == ["missing-history"]
    assert isinstance(result.value(cells.skeleton.capped), Unknown)
    assert isinstance(result.value(cells.actin_in_F), Unknown), "exchange reads the cap"
    assert result.value(cells.skeleton.bound) == Known(True), "what does not depend on it is kept"


def test_a_supplied_age_is_carried_into_the_run() -> None:
    result = _bound_at_the_start(elapsed=0.25 * T).execute()
    assert result.status == "settled"
    assert result.occurrences(cells.skeleton.cap) == Known((0.75 * T,))
    assert result.value(cells.actin_in_F) == Known(4.75 * U)


# ----- a spent opportunity and its renewal ------------------------------------------------------------


class Notice(Component):
    source = "An event that may act again each time its condition returns. Invented."

    thing: Subject = role("thing")

    high = signal(False, then=[(1 * T, True), (2 * T, False), (3 * T, True)])
    seen = published(flag(on=thing))
    notice = event(when=high, sets=[seen.to(True)], once=False)


def test_an_event_that_may_repeat_is_renewed_when_its_condition_lapses() -> None:
    cell = Cell("cell")
    notice = Notice(thing=cell.subject("thing", "thing"))
    result = run(compose(cell, notice), label="notice", until=4 * T, start={notice.seen: False}).execute()
    assert result.occurrences(notice.notice) == Known((1 * T, 3 * T))


class Flicker(Component):
    source = "Two immediate actions that undo each other. Invented."

    lamp: Subject = role("lamp")

    lit = published(flag(on=lamp))
    on = event(when=~lit, sets=[lit.to(True)], once=False)
    off = event(when=lit, sets=[lit.to(False)], once=False)


def test_an_endless_chain_of_immediate_actions_is_reported() -> None:
    cell = Cell("cell")
    flicker = Flicker(lamp=cell.subject("lamp", "lamp"))
    result = run(compose(cell, flicker), label="flicker", until=1 * T, start={flicker.lit: False}).execute()
    (finding,) = result.findings
    assert finding.code == "no-stable-state" and finding.at == 0 * T
    assert set(finding.where) == {"flicker.on", "flicker.off"}
    assert isinstance(result.value(flicker.lit), Unknown)
    assert result.value(flicker.lit, 0 * T, before=True) == Known(False)


# ----- claims at the same instant ------------------------------------------------------------------


class Job(Component):
    source = "A job that needs something present for two seconds. Invented."

    job: Subject = role("job")
    present: PublishedFlag = reads_flag()

    done = published(flag(on=job))
    finish = event(after=held(present, 2 * s), sets=[done.to(True)])


class Withdrawal(Component):
    source = "A contribution that withdraws the thing at exactly two seconds. Invented."

    thing: Subject = role("thing")

    present = published(flag(on=thing))
    timer = signal(False, then=[(2 * s, True)])
    withdraw = event(when=timer & present, sets=[present.to(False)])


def _withdrawal_at_two_seconds() -> tuple[Job, Withdrawal, Run]:
    cell = Cell("cell")
    withdrawal = Withdrawal(thing=cell.subject("thing", "thing"))
    job = Job(job=cell.subject("job", "job"), present=withdrawal.present)
    open_run = run(
        compose(cell, job, withdrawal),
        label="a wait of two seconds and a withdrawal at two seconds",
        until=4 * s,
        start={withdrawal.present: True, job.done: False},
        waits_start_at_zero=True,
    )
    return job, withdrawal, open_run


def test_chapter_21_opening_question_has_two_answers_until_someone_chooses() -> None:
    """At exactly two seconds a third contribution withdraws something the waiting job needs."""
    job, withdrawal, open_run = _withdrawal_at_two_seconds()
    result = open_run.execute()
    assert result.status == "open"
    (finding,) = result.findings
    assert finding.code == "unsettled-order" and finding.at == 2 * s
    done = result.value(job.done)
    assert isinstance(done, Alternatives)
    assert {answer for _, answer in done.outcomes} == {Known(True), Known(False)}
    assert result.value(withdrawal.present) == Known(False), "both histories agree on the withdrawal"

    job_first = open_run.with_rules(first(job.finish, then=withdrawal.withdraw)).execute()
    assert job_first.status == "settled" and job_first.value(job.done) == Known(True)
    withdrawn_first = open_run.with_rules(first(withdrawal.withdraw, then=job.finish)).execute()
    assert withdrawn_first.status == "settled"
    assert withdrawn_first.value(job.done) == Known(False)
    assert withdrawn_first.occurrences(job.finish) == Known(())


def test_association_enables_binding_at_the_same_instant_with_no_rule() -> None:
    """A write that enables another action needs no joint rule. It is reconsidered at once."""
    result = cells.cell_1.execute()
    acted = [(o.time, o.event) for o in result.history().occurrences]
    assert acted[:2] == [(Fraction(1), "skeleton.associate"), (Fraction(1), "skeleton.bind_adducin")]
    assert result.findings == ()


def test_the_order_files_are_loaded_in_is_irrelevant() -> None:
    parts: list[Cell | Component] = [
        cells.patch,
        cells.skeleton,
        cells.exchange,
        marker.added,
        marker.marker,
    ]
    forward = marker.tie.with_model(compose(*parts), label="forward").execute()
    backward = marker.tie.with_model(compose(*reversed(parts)), label="backward").execute()
    assert [h.choices for h in forward.histories] == [h.choices for h in backward.histories]
    assert forward.value(marker.marker.holder) == backward.value(marker.marker.holder)
    assert forward.findings == backward.findings


# ----- what nobody decided is not invented -----------------------------------------------------------


class Drain(Component):
    source = "A drain with no rule for an empty tank. Invented."

    level: Stock = reads_amount(U)
    spilled: Stock = reads_amount(U)

    out = flow(source=level, target=spilled, rate=1 * U / T, publish_total=True)


def test_a_rate_with_no_rule_for_an_empty_source_stops_at_depletion() -> None:
    cell = Cell("cell")
    tank = cell.subject("tank", "tank")
    level, spilled = cell.stock(tank, "water", U), cell.stock(tank, "spilled", U)
    drain = Drain(level=level, spilled=spilled)
    result = run(
        compose(cell, drain), label="drain", until=4 * T, start={level: 2 * U, spilled: 0 * U}
    ).execute()
    (finding,) = result.findings
    assert finding.code == "overdrawn-stock" and finding.at == 2 * T
    assert result.value(level, 1 * T) == Known(1 * U)
    assert result.value(level, 2 * T, before=True) == Known(0 * U)
    assert result.value(drain.out.total, 2 * T, before=True) == Known(2 * U)
    assert isinstance(result.value(level, 3 * T), Unknown)
    assert isinstance(result.value(spilled, 3 * T), Unknown)


class Valve(Component):
    source = "A valve that opens above 2 U and drains faster than the tap fills. Invented."

    level: Stock = reads_amount(U)

    fill = flow(source=external("tap"), target=level, rate=1 * U / T)
    drain = flow(source=level, target=external("sink"), rate=when(level > 2 * U, 3 * U / T))


def test_a_boundary_with_no_consistent_continuation_is_reported() -> None:
    """Off, the level rises past 2. On, it falls back. Neither choice agrees with itself."""
    cell = Cell("cell")
    level = cell.stock(cell.subject("tank", "tank"), "water", U)
    valve = Valve(level=level)
    result = run(compose(cell, valve), label="valve", until=5 * T, start={level: 0 * U}).execute()
    (finding,) = result.findings
    assert finding.code == "no-continuation" and finding.at == 2 * T
    assert result.value(level, 2 * T, before=True) == Known(2 * U)
    assert isinstance(result.value(level, 3 * T), Unknown)


def test_an_unknown_start_is_carried_to_what_depends_on_it_and_no_further() -> None:
    result = cells.cell_1.changing(
        {cells.actin_in_L: unknown("The local pool was not measured.")}, label="pool unknown"
    ).execute()
    assert result.status == "open"
    for fact in (cells.actin_in_L, cells.actin_in_F, cells.exchange.add.total):
        answer = result.value(fact, 1 * T)
        assert isinstance(answer, Unknown) and "not measured" in answer.reason
    assert result.value(cells.skeleton.capped, 3 * T) == Known(True)
    assert result.occurrences(cells.skeleton.cap) == Known((2 * T,))


# ----- a description that cannot be run ---------------------------------------------------------------


def test_a_malformed_description_is_refused_with_its_findings() -> None:
    incomplete = run(cells.model, label="no start", until=3 * T)
    with pytest.raises(ExecutionRefused) as refused:
        incomplete.execute()
    assert {d.code for d in refused.value.findings} == {"missing-start"}
    assert "What is F.actin at the start?" in str(refused.value)


def test_a_run_with_no_clock_cannot_be_executed() -> None:
    from examples.ch19_foundations.several import two_authors

    with pytest.raises(ExecutionUnavailable, match="no clock"):
        two_authors.execute()


def test_a_rate_per_second_cannot_run_on_a_clock_in_T() -> None:
    cell, subject, level = _tank()
    tank = Tank(tank=subject, level=level)
    wrong = run(
        compose(cell, tank),
        label="tank",
        until=5 * s,
        start={level: 0 * U, tank.reached: False, tank.passed: False},
    )
    with pytest.raises(ExecutionRefused) as refused:
        wrong.execute()
    assert {d.code for d in refused.value.findings} == {"time-unit"}


def test_nothing_is_reported_outside_the_run() -> None:
    result = cells.cell_1.execute()
    from cellmodel import Inapplicable

    assert isinstance(result.value(cells.actin_in_F, 4 * T), Inapplicable)
    assert isinstance(result.value("F.colour"), Inapplicable)
    assert result.first_time(cells.actin_in_F >= 7 * U) == Known(nothing)
    assert result.first_time(cells.actin_in_F >= 5.5 * U) == Known(1.5 * T)


# ----- the boundary chapter 18 leaves open ------------------------------------------------------------


def test_chapter_18_an_emptying_cytoplasm_has_no_consistent_continuation() -> None:
    """Chapter 18: a check at the instant of contact does not guarantee a unique continuation.

    With one unit in the cytoplasm the faster pump empties it at t = 2 ln 2.
    Empty, the pump requests nothing and the return path refills the
    cytoplasm. Refilled, the pump runs and empties it. The engine reports the
    instant and the rules involved, and draws nothing below zero.
    """
    emptying = calcium.edited.changing({calcium.C: 1 * U}, label="cytoplasm starts at 1 U")
    result = emptying.execute()
    (finding,) = result.findings
    assert finding.code == "no-continuation"
    assert finding.where == ("pump.pump", "return.back"), "the two rules that meet at the boundary"
    assert "C.calcium" in finding.question
    assert finding.at is not None, "C = 2 exp(−t/2) − 1 reaches zero at t = 2 ln 2"
    assert abs(float(finding.at.value) - 2 * log(2)) < 1e-6
    assert about(result.value(calcium.C, 0.5 * T), 4) == round(2 * exp(-0.25) - 1, 4)
    assert isinstance(result.value(calcium.C), Unknown)
    assert isinstance(result.value(calcium.pump.pump.total), Unknown)
    # The slower pump never empties the cytoplasm, so the same start has one history.
    assert calcium.unphosphorylated.changing({calcium.C: 1 * U}, label="slow").execute().status == "settled"


class PublishedPump(Component):
    source = "The same pump with its rule for an empty source published as a condition. Invented."

    cytoplasm: Stock = reads_amount(U)
    reticulum: Stock = reads_amount(U)

    pump = flow(source=cytoplasm, target=reticulum, rate=when(cytoplasm > 0 * U, 2 * U / T))


class Leak(Component):
    source = "A drain whose rate follows another amount and has no rule for empty. Invented."

    level: Stock = reads_amount(U)
    driver: Stock = reads_amount(U)

    grow = flow(source=external("feed"), target=driver, rate=1 * U / T)
    out = flow(source=level, target=external("sink"), rate=(1 / T) * driver)


def _calcium(pump_type: type[Component]) -> tuple[Run, Stock]:
    from examples.ch18_time.transfers import ReturnPath

    cell = Cell("cell")
    C = cell.stock(cell.subject("C", "cytoplasm"), "calcium", U)
    S = cell.stock(cell.subject("S", "reticulum"), "calcium", U)
    pump = pump_type(cytoplasm=C, reticulum=S).named("pump")
    back = ReturnPath(cytoplasm=C, reticulum=S).named("return")
    return run(compose(cell, pump, back), label="published", until=3 * T, start={C: 1 * U, S: 2 * U}), C


def test_publishing_the_rule_as_a_condition_gives_the_same_finding() -> None:
    published, C = _calcium(PublishedPump)
    result = published.execute()
    (finding,) = result.findings
    assert finding.code == "no-continuation" and finding.where == ("pump.pump", "return.back")
    assert finding.at is not None and abs(float(finding.at.value) - 2 * log(2)) < 1e-6
    assert about(result.value(C, 1 * T), 4) == round(2 * exp(-0.5) - 1, 4)
    assert isinstance(result.value(C), Unknown)


def test_an_empty_source_is_found_inside_numerical_integration() -> None:
    """level = 1 − t − t²/2 reaches zero at t = √3 − 1. No rate has a rule for it."""
    cell = Cell("cell")
    tank = cell.subject("tank", "tank")
    level, driver = cell.stock(tank, "water", U), cell.stock(tank, "driver", U)
    leak = Leak(level=level, driver=driver)
    result = run(compose(cell, leak), label="leak", until=2 * T, start={level: 1 * U, driver: 1 * U}).execute()
    (finding,) = result.findings
    assert finding.code == "overdrawn-stock" and finding.where == ("tank.water", "leak.out")
    assert finding.at is not None and abs(float(finding.at.value) - (3**0.5 - 1)) < 1e-6
    assert about(result.value(level, 0.5 * T), 6) == 0.375
    assert isinstance(result.value(level), Unknown)
    # After a boundary located numerically, every later value is labelled approximate.
    assert about(result.value(driver), 9) == 3, "the driver does not depend on the leak"


def test_the_opening_rate_at_an_empty_source_follows_the_authors_own_rule() -> None:
    """Ten units on the receiving side and none in the cytoplasm. The pump requests nothing at contact."""
    contact = calcium.edited.changing({calcium.C: 0 * U, calcium.S: 10 * U}, label="contact")
    assert contact.rate(calcium.pump.pump) == Known(0 * U / T), "at the instant itself"
    result = contact.execute()
    assert result.status == "settled"
    assert result.rate(calcium.pump.pump, 0 * T) == Known(2 * U / T), "from that instant on"
    assert about(result.value(calcium.C, 1 * T), 3) > 0


def test_a_held_rate_has_no_rule_for_an_empty_source() -> None:
    """Held for a third second, the pump chapter's rate would take ATP below zero."""
    from cellmodel import amol
    from examples.ch13_physics import run as physics

    three = dataclasses.replace(physics.two_seconds, until=3 * s).sensed(every=1 * s).execute()
    (finding,) = three.findings
    assert finding.code == "overdrawn-stock" and finding.at == (2 + Fraction(5, 6)) * s
    assert three.value(physics.atp, 2 * s) == Known(1 * amol)
    assert isinstance(three.value(physics.atp), Unknown)
    assert three.value(physics.na_out, 2 * s) == Known((70 + 21 - 4) * amol)

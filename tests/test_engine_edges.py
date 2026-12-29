"""Further cases of the engine, on small invented models."""

from __future__ import annotations

import dataclasses
from fractions import Fraction
from math import exp

import pytest

from cellmodel import (
    Approximate,
    Cell,
    Component,
    ExecutionRefused,
    Flow,
    Inapplicable,
    Known,
    Run,
    Saved,
    Stock,
    Subject,
    T,
    U,
    Unknown,
    accurate,
    at,
    compose,
    event,
    external,
    flag,
    flow,
    left_edge,
    parameter,
    priority,
    proportional,
    published,
    reads_amount,
    reads_flow,
    role,
    run,
    s,
    share,
    signal,
    when,
)
from examples.ch01_filament import cells
from examples.ch07_functions import run as rna
from examples.ch10_sharing import run as sharing
from examples.ch10_sharing.supply import Claimant
from examples.ch17_marker import run as marker
from examples.ch18_time import run as calcium
from tests.helpers import about, close, number


# ----- supplied inputs --------------------------------------------------------------------------


class Tap(Component):
    source = "A tap switched on at 1 T and off at 3 T. Invented."

    level: Stock = reads_amount(U)

    open_ = signal(False, then=[(1 * T, True), (3 * T, False)])
    fill = flow(source=external("mains"), target=level, rate=when(open_, 2 * U / T))


def _tap() -> tuple[Tap, Stock, Cell]:
    cell = Cell("cell")
    level = cell.stock(cell.subject("tank", "tank"), "water", U)
    return Tap(level=level), level, cell


def test_a_supplied_change_applies_from_its_stated_time() -> None:
    tap, level, cell = _tap()
    result = run(compose(cell, tap), label="tap", until=4 * T, start={level: 0 * U}).execute()
    assert [number(result.value(level, t * T)) for t in (1, 2, 3, 4)] == [0, 2, 4, 4]
    assert result.rate(tap.fill, 1 * T) == Known(2 * U / T), "the new value applies from 1 T on"
    assert result.rate(tap.fill, 3 * T) == Known(0 * U / T)
    assert result.value(tap.open_, 1 * T, before=True) == Known(False)
    assert result.value(tap.open_, 1 * T) == Known(True)


def test_a_sensing_schedule_sees_a_supplied_change_only_at_its_next_instant() -> None:
    """Sensed every 2 T, the tap opened at 1 T is first seen at 2 T and its closing at 4 T."""
    tap, level, cell = _tap()
    sensed = run(compose(cell, tap), label="tap", until=5 * T, start={level: 0 * U}).sensed(every=2 * T)
    result = sensed.execute()
    assert [number(result.value(level, t * T)) for t in (1, 2, 3, 4, 5)] == [0, 0, 2, 4, 4]
    assert "sensed every 2 T" in result.render()


def test_a_sensing_period_must_be_a_positive_time_in_the_runs_unit() -> None:
    tap, level, cell = _tap()
    plain_run = run(compose(cell, tap), label="tap", until=4 * T, start={level: 0 * U})
    for wrong in (0 * T, 1 * s, 1 * U):
        with pytest.raises((ExecutionRefused, ValueError)):
            plain_run.sensed(every=wrong).execute()


# ----- sharing --------------------------------------------------------------------------------------


class RefilledPool(Component):
    source = "A pool with a proportional policy and a capacity that follows its stock. Invented."

    supply: Stock = reads_amount(U)

    per_unit = parameter(1 / T)
    sharing = share(supply, capacity=per_unit * supply, grant=proportional)


def test_a_policy_whose_capacity_follows_the_stock_is_integrated() -> None:
    """Capacity S per T, shared 2 to 1. S = 4 exp(−t) while requests exceed capacity."""
    cell = Cell("cell")
    pool = cell.subject("pool", "pool")
    supply = cell.stock(pool, "material", U)
    one, two = cell.stock(cell.subject("a", "a"), "work", U), cell.stock(cell.subject("b", "b"), "work", U)
    first = Claimant(supply=supply, work=one).named("first")
    second = Claimant(supply=supply, work=two).named("second")
    model = compose(cell, first, second, RefilledPool(supply=supply))
    result = run(
        model,
        label="capacity follows stock",
        until=3 * T,
        start={supply: 2 * U, one: 0 * U, two: 0 * U},
        parameters={second.request: 1 * U / T},
    ).execute()
    assert result.status == "settled"
    assert about(result.value(supply), 6) == round(2 * exp(-3), 6)
    assert about(result.value(one), 6) == round(2 * (2 - 2 * exp(-3)) / 3, 6)
    assert about(result.value(two), 6) == round((2 - 2 * exp(-3)) / 3, 6)
    assert close(result.unaccounted(supply), 9) == 0


class ThreeWayPool(Component):
    source = "A pool that serves one named claimant first. Invented."

    supply: Stock = reads_amount(U)
    first: Flow = reads_flow(U / T)

    sharing = share(supply, capacity=when(supply > 0, 3 * U / T), grant=priority(first))


def _three_claimants(capacity: int, *ranked: int) -> tuple[Run, list[Stock], Stock]:
    class RankedPool(Component):
        source = "A pool that serves named claimants in order. Invented."

        supply: Stock = reads_amount(U)
        first: Flow = reads_flow(U / T)
        second: Flow = reads_flow(U / T)

        sharing = share(
            supply,
            capacity=when(supply > 0, capacity * U / T),
            grant=priority(first, second) if len(ranked) > 1 else priority(first),
        )

    cell = Cell("cell")
    supply = cell.stock(cell.subject("pool", "pool"), "material", U)
    works = [cell.stock(cell.subject(n, n), "work", U) for n in ("a", "b", "c")]
    claimants = [Claimant(supply=supply, work=w).named(n) for w, n in zip(works, ("one", "two", "three"))]
    order = [claimants[i].use for i in ranked]
    pool = RankedPool(supply=supply, first=order[0], second=order[-1])
    three = run(
        compose(cell, *claimants, pool),
        label="three claimants",
        until=1 * T,
        start={supply: 9 * U, **{w: 0 * U for w in works}},
    )
    return three, works, supply


def test_priority_serves_the_ranked_claimants_in_order() -> None:
    three, works, supply = _three_claimants(3, 2, 0)
    result = three.execute()
    assert result.status == "settled"
    assert [number(result.value(w)) for w in works] == [1, 0, 2], "the third first, then the first"
    assert result.value(supply) == Known(6 * U)


def test_a_shortfall_between_claimants_the_policy_does_not_rank_is_left_open() -> None:
    """One claimant is ranked. The other two want 4 U/T of the 1 U/T that remains. No order is invented."""
    three, works, supply = _three_claimants(3, 0)
    result = three.execute()
    (finding,) = result.findings
    assert finding.code == "unranked-claimants"
    assert set(finding.where) == {"pool.material", "rankedpool.sharing", "three.use", "two.use"}
    assert isinstance(result.value(works[1]), Unknown) and isinstance(result.value(works[2]), Unknown)
    assert isinstance(result.value(supply), Unknown)
    # The ranked claimant's own rate reads the stock, which is now unknown.
    assert isinstance(result.value(works[0]), Unknown)
    assert result.value(supply, 0 * T, before=True) == Known(9 * U)


def test_unranked_claimants_are_all_served_when_enough_remains() -> None:
    three, works, supply = _three_claimants(6, 0)
    result = three.execute()
    assert result.status == "settled"
    assert [number(result.value(w)) for w in works] == [2, 2, 2]


def test_the_edition_runs_conserve_what_they_move() -> None:
    for policy in (sharing.four_proportional, sharing.two_proportional, sharing.four_priority):
        result = policy.execute()
        total = sum(number(result.value(k)) for k in (sharing.supply, sharing.work_1, sharing.work_2))
        assert total == number(result.value(sharing.supply, 0 * T))


# ----- accuracy --------------------------------------------------------------------------------------


def test_a_looser_tolerance_is_named_in_the_answer() -> None:
    loose = calcium.edited.solved_by(accurate(1e-4)).execute().value(calcium.S)
    tight = calcium.edited.execute().value(calcium.S)
    assert isinstance(loose, Approximate) and "0.0001" in loose.method
    assert isinstance(tight, Approximate) and "1e-09" in tight.method
    truth = 4 - 2 * exp(-1.5)
    assert abs(about(tight, 12) - truth) < 1e-8
    assert abs(about(loose, 12) - truth) < 1e-3


def test_the_left_edge_method_converges_on_the_continuous_answer() -> None:
    continuous = about(rna.no_control.execute().value(rna.R), 9)
    errors = []
    for step in (Fraction(1, 4), Fraction(1, 16), Fraction(1, 64)):
        answer = rna.no_control.solved_by(left_edge(step * s)).execute().value(rna.R)
        errors.append(abs(about(answer, 9) - continuous))
    assert errors[0] > errors[1] > errors[2] and errors[2] < 0.01
    assert 3 < errors[0] / errors[1] < 5, "first order: a quarter of the step, a quarter of the error"


def test_a_numerical_step_must_divide_into_the_run() -> None:
    result = rna.no_control.solved_by(left_edge(Fraction(3, 4) * s)).execute()
    assert about(result.value(rna.R), 6) > 4, "the last step is shortened to end at the horizon"


# ----- questions --------------------------------------------------------------------------------------


def test_questions_outside_what_was_declared_are_inapplicable() -> None:
    result = cells.cell_1.execute()
    assert isinstance(result.value("nobody.nothing"), Inapplicable)
    assert isinstance(result.rate("nobody.nothing"), Inapplicable)
    assert isinstance(result.change("nobody.nothing"), Inapplicable)
    with pytest.raises(ValueError, match="timed in"):
        result.value(cells.actin_in_F, 1 * s)


def test_a_rate_can_be_asked_at_any_time() -> None:
    result = cells.cell_1.execute()
    add = cells.exchange.add
    assert [result.rate(add, t * T) for t in (0, 1.9, 2, 3)] == [
        Known(2 * U / T),
        Known(2 * U / T),
        Known(0 * U / T),
        Known(0 * U / T),
    ]
    moving = calcium.edited.execute()
    assert about(moving.rate(calcium.back.back, 1 * T), 6) == round((4 - 2 * exp(-0.5)) / 2, 6)


def test_a_first_time_inside_numerical_integration_is_approximate() -> None:
    result = calcium.edited.execute()
    found = result.first_time(calcium.S >= 3 * U)
    assert isinstance(found, Approximate)
    from math import log

    assert abs(float(found.value.value) - 2 * log(2)) < 1e-6  # type: ignore[union-attr]
    never = result.first_time(calcium.S >= 5 * U)
    assert isinstance(never, Approximate) and never.value == __import__("cellmodel").nothing
    assert "numerical integration" in never.method, "a search that finds nothing proves nothing"


def test_a_result_with_alternatives_answers_what_they_share() -> None:
    tie = marker.tie.execute()
    assert tie.value(cells.actin_in_F, 2.5 * T) == Known(6 * U)
    assert tie.rate(cells.exchange.add, 2.5 * T) == Known(0 * U / T)
    assert tie.unaccounted(cells.actin_in_F) == Known(0 * U)
    with pytest.raises(LookupError, match="kept 2 histories"):
        tie.history()


# ----- saved states ------------------------------------------------------------------------------------


def test_an_open_result_can_be_saved_and_resumed_and_stays_open() -> None:
    first_part = sharing.no_policy.execute(until=1 * T)
    saved = Saved.from_json(first_part.saved().to_json())
    assert saved == first_part.saved()
    resumed = sharing.no_policy.resume(saved)
    assert resumed.status == "open"
    lost = resumed.value(sharing.supply)
    assert isinstance(lost, Unknown) and "no owner publishes a policy" in lost.reason


def test_each_alternative_can_be_saved_and_continued_separately() -> None:
    tie = marker.tie.execute(until=2 * T)
    outcomes = set()
    for index in range(len(tie.histories)):
        resumed = marker.tie.resume(Saved.from_json(tie.saved(history=index).to_json()))
        assert resumed.unique
        outcomes.add(str(resumed.value(marker.marker.holder).value))  # type: ignore[union-attr]
        assert resumed.value(cells.actin_in_F) == Known(6 * U)
    assert outcomes == {"E", "nothing"}


def test_a_saved_state_belongs_to_one_description() -> None:
    saved = cells.cell_1.execute(until=1 * T).saved()
    with pytest.raises(ValueError, match="another description"):
        sharing.four_proportional.resume(saved)


def test_resuming_cannot_go_backwards() -> None:
    saved = cells.cell_1.execute(until=2 * T).saved()
    with pytest.raises(ValueError):
        cells.cell_1.resume(saved, until=1 * T)
    assert cells.cell_1.resume(saved, until=2 * T).value(cells.actin_in_F) == Known(6 * U)


def test_an_observation_made_before_a_restart_is_not_replayed() -> None:
    watched = dataclasses.replace(cells.cell_1, observations=(at(1 * T, cells.actin_in_F), at(3 * T, cells.actin_in_F)))
    resumed = watched.resume(watched.execute(until=2 * T).saved())
    answers = {r.at: r.answer for r in resumed.observations()}
    assert isinstance(answers[1 * T], Inapplicable), "1 T is before the checkpoint"
    assert answers[3 * T] == Known(6 * U)


# ----- an event that reads what it cannot know ------------------------------------------------------------


class Gate(Component):
    source = "A gate that opens when the level falls to 1 U. Invented."

    gate: Subject = role("gate")
    level: Stock = reads_amount(U)

    open_ = published(flag(on=gate))
    opening = event(when=level <= 1 * U, sets=[open_.to(True)])


def test_an_event_whose_condition_reads_an_unknown_is_undecided_not_skipped() -> None:
    cell = Cell("gates")
    gate = Gate(gate=cell.subject("gate", "gate"), level=sharing.supply)
    model = compose(sharing.cell, sharing.synthesis, sharing.other, cell, gate)
    result = sharing.no_policy.with_model(model, label="gate on an unshared stock").changing(
        {gate.open_: False}, label="gate on an unshared stock"
    ).execute()
    answer = result.value(gate.open_, 2 * T)
    assert isinstance(answer, Unknown)
    assert isinstance(result.occurrences(gate.opening), Unknown)
    assert result.value(gate.open_, 0 * T, before=True) == Known(False)


# ----- an effort limit proves nothing by itself --------------------------------------------------------------


def test_reaching_a_limit_on_changes_is_reported_as_a_limit(monkeypatch: pytest.MonkeyPatch) -> None:
    import cellmodel.engine as engine

    monkeypatch.setattr(engine, "BOUNDARY_LIMIT", 2)
    result = cells.cell_1.execute()
    (finding,) = result.findings
    assert finding.code == "effort-limit" and finding.at == 2 * T
    assert "alone does not prove" in finding.because
    assert result.value(cells.actin_in_F, 2 * T, before=True) == Known(6 * U), "what was established is kept"
    assert isinstance(result.value(cells.actin_in_F), Unknown)


def test_reaching_a_limit_on_immediate_actions_is_reported_as_a_limit(monkeypatch: pytest.MonkeyPatch) -> None:
    import cellmodel.engine as engine

    monkeypatch.setattr(engine, "SAME_INSTANT_LIMIT", 1)
    result = cells.cell_1.execute()
    (finding,) = result.findings
    assert finding.code == "effort-limit" and finding.at == 1 * T
    assert "proves neither" in finding.because
    assert finding.where == ("skeleton.associate",), "the rule that had acted at this instant"
    assert result.value(cells.actin_in_F, 1 * T, before=True) == Known(5 * U)


def test_a_fraction_that_outgrows_its_use_is_rounded_and_the_answer_says_so() -> None:
    """Held rates through A/(4 + A) double their digits each second. After enough samples they are rounded."""
    from examples.ch19_foundations import pump as relations

    long_run = dataclasses.replace(relations.two_seconds, until=2 * s).sensed(every=Fraction(1, 16) * s)
    result = long_run.execute()
    answer = result.value(relations.pump.N)
    assert isinstance(answer, Approximate) and "rounded" in answer.method
    # Holding rates over 1/16 s is what the left-edge method does with that step.
    stepped = relations.two_seconds.solved_by(left_edge(Fraction(1, 16) * s)).execute()
    assert abs(about(answer, 12) - about(stepped.value(relations.pump.N), 12)) < 1e-9
    assert 15.286 < about(answer, 3) < 15.548, "between the table's rows for 1/8 s and 1/256 s"
    exact = relations.two_seconds.sensed(every=1 * s).execute().value(relations.pump.N)
    assert isinstance(exact, Known)


# ----- what does not depend on the units chosen ---------------------------------------------


@pytest.mark.parametrize("per", [Fraction(1), Fraction(1, 10**9), Fraction(10**9)])
def test_the_size_of_the_time_unit_changes_no_located_time(per: Fraction) -> None:
    """Chapter 18's pump with an alarm at 3 U, in a time unit a thousand million times larger or smaller."""
    from math import log

    from cellmodel.units import time_unit

    clock = time_unit({Fraction(1): "T1", Fraction(1, 10**9): "GT", Fraction(10**9): "nT"}[per])

    class Patch(Component):
        source = "Invented."
        thing: Subject = role("thing")
        C: Stock = reads_amount(U)
        S: Stock = reads_amount(U)
        v = parameter(2 / per * U / clock)
        half = parameter(Fraction(1, 2) / per / clock)
        rang = published(flag(on=thing))
        pump = flow(source=C, target=S, rate=v, publish_total=True)
        back = flow(source=S, target=C, rate=half * S, publish_total=True)
        ring = event(when=S >= 3 * U, sets=[rang.to(True)])

    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    C, S = cell.stock(thing, "C", U), cell.stock(thing, "S", U)
    patch = Patch(thing=thing, C=C, S=S)
    result = run(
        compose(cell, patch),
        label="patch",
        until=3 * per * clock,
        start={C: 8 * U, S: 2 * U, patch.rang: False},
    ).execute()
    rings = result.occurrences(patch.ring)
    assert isinstance(rings, Approximate) and isinstance(rings.value, tuple)
    found = float(rings.value[0].value / per)
    assert abs(found - 2 * log(2)) < 1e-8
    assert abs(about(result.value(S), 12) - (4 - 2 * exp(-1.5))) < 1e-8


class Fading(Component):
    source = "Invented."
    thing: Subject = role("thing")
    S: Stock = reads_amount(U)
    k = parameter(1 / T)
    bell = signal(False, then=[(1 * T, True)])
    heard = published(flag(on=thing))
    decay = flow(source=S, target=external("sink"), rate=k * S)
    hear = event(when=bell & (S >= 0.5 * U), sets=[heard.to(True)])


def test_an_event_judged_on_an_approximate_value_is_approximate_at_an_exact_time() -> None:
    """The bell rings at exactly 1 T. Whether it is heard depends on S, which was integrated."""
    cell = Cell("cell")
    thing = cell.subject("thing", "thing")
    S = cell.stock(thing, "S", U)
    fading = Fading(thing=thing, S=S)
    result = run(
        compose(cell, fading), label="fading", until=2 * T, start={S: 2 * U, fading.heard: False}
    ).execute()
    heard = result.occurrences(fading.hear)
    assert isinstance(heard, Approximate) and heard.value == (1 * T,)
    flagged = result.value(fading.heard)
    assert isinstance(flagged, Approximate) and flagged.value is True
    assert result.value(fading.heard, 0 * T) == Known(False)


def test_stock_floor_inside_a_constant_rate_step() -> None:
    """The rising product starts at zero. Substrate runs out at exactly 2/3 T."""
    class Conversion(Component):
        source = "Illustrative conversion at fixed demand."
        substrate: Stock = reads_amount(U)
        product: Stock = reads_amount(U)
        convert = flow(source=substrate, target=product, rate=3 * U / T)

    cell = Cell("cell")
    pool = cell.subject("pool", "pool")
    substrate = cell.stock(pool, "substrate", U)
    product = cell.stock(pool, "product", U)
    component = Conversion(substrate=substrate, product=product)
    plan = run(compose(cell, component), label="consume", until=1 * T,
               start={substrate: 2 * U, product: 0 * U})
    for method in (plan, plan.solved_by(left_edge(1 * T))):
        result = method.execute()
        assert result.status == "open"
        finding, = result.histories[0].branch.findings
        assert finding.code == "overdrawn-stock"
        assert finding.at == Fraction(2, 3) * T
        assert finding.where == (substrate.key, component.convert.key)
        for stock in (substrate, product):
            answer = result.value(stock, Fraction(1, 3) * T)
            assert isinstance(answer, (Known, Approximate))
            assert isinstance(answer, Known) == (method is plan)
            assert answer.value == 1 * U

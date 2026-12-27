"""A repeatable check of a saved state (chapter 21).

The chapter lists nine edits that must leave a stated thing unchanged. Each
row of its table is one test here, in the same order.
"""

from __future__ import annotations

import dataclasses
from fractions import Fraction

import pytest

from cellmodel import (
    Alternatives,
    Cell,
    Component,
    Inapplicable,
    Known,
    Quantity,
    Result,
    Run,
    Saved,
    Stock,
    Subject,
    T,
    U,
    Unit,
    Unknown,
    amol,
    at,
    compose,
    derive,
    event,
    external,
    flag,
    flow,
    held,
    left_edge,
    nothing,
    published,
    reads_amount,
    role,
    run,
    s,
    time_unit,
    uniform,
)
from examples.ch01_filament import cells
from examples.ch13_physics import run as physics
from examples.ch15_observations import visitors
from examples.ch17_marker import run as marker
from examples.ch17_marker.marker import Marker
from examples.ch01_filament.exchange import Exchange
from examples.ch01_filament.skeleton import Skeleton
from examples.ch18_time import run as calcium
from examples.ch19_foundations import pump as relations
from tests.helpers import close

ms = time_unit("ms")


# ----- 1 · Add reports before and after a threshold ------------------------------------------


def test_reports_around_a_threshold_change_no_action_and_no_balance() -> None:
    quiet = marker.first_start.execute()
    around = [Fraction(n, 100) for n in (149, 150, 151, 199, 200, 201)]
    watched = dataclasses.replace(
        marker.first_start,
        observations=tuple(at(t * T, cells.actin_in_F, cells.actin_in_L) for t in around),
    ).execute()
    assert watched.history().occurrences == quiet.history().occurrences
    for fact in (cells.actin_in_F, cells.actin_in_L, cells.exchange.add.total):
        for time in (1, 2, 3):
            assert watched.value(fact, time * T) == quiet.value(fact, time * T)


# ----- 2 · Express seconds in milliseconds ---------------------------------------------------


def _tank(clock: Unit, per_second: int) -> tuple[type[Component], Fraction]:
    """A tank with a rate, a threshold and a wait, written for one unit of time."""
    scale = Fraction(per_second)

    class Tank(Component):
        source = "A rate, a threshold and a wait, with every time written in one unit. Invented."

        tank: Subject = role("tank")
        level: Stock = reads_amount(U)

        reached = published(flag(on=tank))
        confirmed = published(flag(on=tank))

        fill = flow(source=external("tap"), target=level, rate=(2 / scale) * U / clock)
        reach = event(when=level >= 3 * U, sets=[reached.to(True)])
        confirm = event(after=held(reached, scale / 2 * clock), sets=[confirmed.to(True)])

    return Tank, scale


@pytest.mark.parametrize(("clock", "per_second"), [(s, 1), (ms, 1000)], ids=["seconds", "milliseconds"])
def test_a_change_of_time_unit_rescales_every_time_and_nothing_else(clock: Unit, per_second: int) -> None:
    Tank, scale = _tank(clock, per_second)
    cell = Cell("cell")
    subject = cell.subject("tank", "tank")
    level = cell.stock(subject, "water", U)
    tank = Tank(tank=subject, level=level)
    result = run(
        compose(cell, tank),
        label=f"tank in {clock}",
        until=4 * scale * clock,
        start={level: 0 * U, tank.reached: False, tank.confirmed: False},  # type: ignore[attr-defined]
        waits_start_at_zero=True,
    ).execute()
    seconds = {
        o.event: o.time / scale for o in result.history().occurrences
    }
    assert seconds == {"tank.reach": Fraction(3, 2), "tank.confirm": 2}
    assert result.value(level) == Known(8 * U)
    assert result.value(level, Fraction(3, 2) * scale * clock) == Known(3 * U)


# ----- 3 · Rename or reorder independent contributors ------------------------------------------


def test_renaming_and_reordering_contributors_changes_no_result() -> None:
    skeleton = Skeleton(filament=cells.F, end=cells.E, spectrin=cells.S, adducin=cells.A).named("membrane")
    exchange = Exchange(
        capped=skeleton.capped, filament=cells.actin_in_F, supply=cells.actin_in_L
    ).named("turnover")
    tag = Marker(
        marker=marker.M, end=cells.E, capped=skeleton.capped, size=cells.actin_in_F, supply=cells.actin_in_L
    ).named("tag")
    renamed = run(
        compose(tag, marker.added, exchange, skeleton, cells.patch),
        label="renamed and reordered",
        until=3 * T,
        start={
            cells.actin_in_F: 4 * U,
            cells.actin_in_L: 4 * U,
            skeleton.partner: nothing,
            skeleton.bound: False,
            skeleton.capped: False,
            tag.holder: nothing,
        },
        waits_start_at_zero=True,
        parameters={tag.threshold: 6 * U},
    )
    ours, theirs = renamed.execute(), marker.tie.execute()
    assert len(ours.histories) == len(theirs.histories) == 2
    for fact in ("F.actin", "L.actin", "E.capped", "A.bound", "S.partner"):
        for time in (1, 2, 3):
            assert ours.value(fact, time * T) == theirs.value(fact, time * T)

    def outcomes(result: Result) -> list[str]:
        holder = result.value("M.holder")
        assert isinstance(holder, Alternatives)
        return sorted(str(answer) for _, answer in holder.outcomes)

    assert outcomes(ours) == outcomes(theirs) == ["E", "nothing"]
    assert [f.at for f in ours.findings] == [f.at for f in theirs.findings] == [2 * T]


# ----- 4 · Add a second reader for one transfer --------------------------------------------------


class Ledger(Component):
    source = "A second reader of both ends of the exchange. It moves nothing. Invented."

    filament: Stock = reads_amount(U)
    supply: Stock = reads_amount(U)

    actin = derive(filament + supply)


def test_a_second_reader_leaves_one_debit_and_one_credit() -> None:
    ledger = Ledger(filament=cells.actin_in_F, supply=cells.actin_in_L)
    read_twice = cells.cell_1.with_model(
        compose(cells.patch, cells.skeleton, cells.exchange, ledger), label="with a ledger"
    ).execute()
    alone = cells.cell_1.execute()
    for time in (Fraction(1, 2), 1, 2, 3):
        assert read_twice.value(ledger.actin, time * T) == Known(8 * U)
        for fact in (cells.actin_in_F, cells.actin_in_L, cells.exchange.add.total):
            assert read_twice.value(fact, time * T) == alone.value(fact, time * T)
    moved = read_twice.transfers(cells.actin_in_F)
    assert moved == {"exchange.add": Known(4 * U), "exchange.remove": Known(-2 * U)}
    assert read_twice.unaccounted(cells.actin_in_F) == Known(0 * U)
    assert read_twice.unaccounted(cells.actin_in_L) == Known(0 * U)


def test_the_electrical_reader_does_not_spend_the_ions_again() -> None:
    result = physics.two_seconds.sensed(every=1 * s).execute()
    before = result.value(physics.na_in)
    assert result.charge_crossed(physics.surface) == Known(3 * amol)
    assert result.charge_crossed(physics.surface) == Known(3 * amol)
    assert result.value(physics.na_in) == before == Known(13 * amol)
    assert result.unaccounted(physics.na_in) == Known(0 * amol)


# ----- 5 · Restart immediately after completion ---------------------------------------------------


def test_a_restart_right_after_completion_replays_nothing() -> None:
    whole = cells.cell_1.execute()
    first_part = cells.cell_1.execute(until=2 * T)
    assert first_part.occurrences(cells.skeleton.cap) == Known((2 * T,)), "the cap closed at the checkpoint"
    saved = Saved.from_json(first_part.saved().to_json())
    assert saved == first_part.saved(), "a saved state survives being written down"
    resumed = cells.cell_1.resume(saved)
    assert resumed.history().occurrences == whole.history().occurrences
    for fact in (cells.actin_in_F, cells.actin_in_L, cells.exchange.add.total, cells.skeleton.capped):
        assert resumed.value(fact) == whole.value(fact)
    earlier = resumed.value(cells.actin_in_F, 1 * T)
    assert isinstance(earlier, Inapplicable), "the resumed result covers only what it ran"


def test_an_unfinished_wait_is_carried_across_a_restart() -> None:
    saved = cells.cell_1.execute(until=1.5 * T).saved()
    progress, counting = saved.waits["skeleton.cap"]
    assert (progress, counting) == (0.5 * T, True)
    resumed = cells.cell_1.resume(Saved.from_json(saved.to_json()))
    assert resumed.occurrences(cells.skeleton.cap) == Known((2 * T,))
    assert resumed.value(cells.actin_in_F) == Known(6 * U)


def test_a_restart_keeps_the_phase_of_sensing() -> None:
    sensed = relations.two_seconds.sensed(every=1 * s)
    saved = sensed.execute(until=0.4 * s).saved()
    assert saved.held is not None and saved.held["pump.cycles"] == 4 * amol / s
    resumed = sensed.resume(Saved.from_json(saved.to_json()))
    assert resumed.value(relations.pump.N) == Known(13 * amol)
    assert resumed.rate(relations.pump.cycles, 0.9 * s) == Known(4 * amol / s)
    assert resumed.rate(relations.pump.cycles, 1 * s) == Known(3 * amol / s)


def test_a_restart_inside_numerical_integration_continues_the_same_law() -> None:
    whole = calcium.edited.execute()
    resumed = calcium.edited.resume(calcium.edited.execute(until=1 * T).saved())
    for fact in (calcium.C, calcium.S, calcium.back.back.total):
        assert close(resumed.value(fact), 6) == close(whole.value(fact), 6)


def test_a_restart_keeps_a_choice_already_made() -> None:
    saved = marker.tie.execute(until=2.5 * T).saved(history=0)
    assert saved.choices == ("marker.attach acts before skeleton.cap",)
    resumed = marker.tie.resume(saved)
    assert resumed.unique and resumed.value(marker.marker.holder) == Known("E")


@pytest.mark.parametrize("which", ["tie", "both_kept"])
@pytest.mark.parametrize("stop", [2 * T, 2.5 * T, 3 * T])
def test_a_restart_keeps_every_history_that_remained(which: str, stop: Quantity) -> None:
    """A result that keeps two histories saved only the first, unless one was named.

    The resumed run then had one history and called the question settled.
    A saved state holds every history, also when it is written out as text.
    """
    kept: Run = getattr(marker, which)
    whole = kept.execute()
    part = kept.execute(until=stop)
    assert len(part.histories) == 2
    saved = Saved.from_json(part.saved().to_json())
    assert len(saved.each()) == 2
    resumed = kept.resume(saved)
    assert len(resumed.histories) == 2
    assert resumed.status == whole.status
    assert resumed.value(marker.marker.holder) == whole.value(marker.marker.holder)
    assert [f.code for f in resumed.findings] == [f.code for f in whole.findings]
    one, other = (kept.resume(part.saved(history=index)) for index in (0, 1))
    assert one.unique and other.unique
    assert one.value(marker.marker.holder) == Known("E")
    assert other.value(marker.marker.holder) != one.value(marker.marker.holder)


# ----- 6 · Refine the numerical step of a held controller -------------------------------------------


def test_refining_the_step_keeps_the_physical_sampling_instants() -> None:
    sensed = relations.two_seconds.sensed(every=1 * s)
    coarse = sensed.solved_by(left_edge(1 * s)).execute()
    for step in (Fraction(1, 2), Fraction(1, 8), Fraction(1, 64)):
        fine = sensed.solved_by(left_edge(step * s)).execute()
        for time in (Fraction(1, 4), Fraction(3, 4), 1, Fraction(3, 2), 2):
            assert fine.rate(relations.pump.cycles, time * s) == coarse.rate(relations.pump.cycles, time * s)
            assert fine.value(relations.pump.N, time * s) == coarse.value(relations.pump.N, time * s)


# ----- 7 · Replace a trajectory with its endpoint ---------------------------------------------------


def test_an_endpoint_serves_the_endpoint_and_nothing_between() -> None:
    result = marker.final_amount_only.execute()
    assert result.value(cells.actin_in_F, 3 * T) == Known(6 * U)
    between = result.value(cells.actin_in_F, 1 * T)
    assert isinstance(between, Unknown) and "supplied only at 3 T" in between.reason
    attach = result.occurrences(marker.marker.attach)
    assert isinstance(attach, Unknown), "the marker's threshold question is unsupported"
    assert [f.code for f in result.findings] == ["depends-on-unknown"]


# ----- 8 · Withdraw completeness of an inventory -----------------------------------------------------


def test_withdrawing_completeness_turns_an_exact_answer_into_an_unknown() -> None:
    record = visitors.reading("+a +b -a")
    assert visitors.final_occupants(record) == Known(1)
    partial = dataclasses.replace(record, complete=False)
    answer = visitors.final_occupants(partial)
    assert isinstance(answer, Unknown) and answer.needs == "Complete coverage."
    assert visitors.entry_count(partial) == Known(2), "what the record still supports is unchanged"


# ----- 9 · Split one description of an outcome into synonyms -----------------------------------------


def test_synonyms_for_one_outcome_keep_its_probability() -> None:
    from examples.ch09_histories.selection import OUTCOMES, candidate_then_outcome

    def first_wins(description: str) -> bool:
        return description.split(",")[0].removesuffix(" (also)") == "first"

    renamed = candidate_then_outcome.then(
        lambda outcome: uniform([outcome, f"{outcome} (also)"])
        if outcome == OUTCOMES["second"][0]
        else uniform([outcome])
    )
    assert len(renamed.outcomes) == len(candidate_then_outcome.outcomes) + 1
    assert renamed.probability(first_wins) == candidate_then_outcome.probability(first_wins)
    assert renamed.probability(first_wins) == Fraction(1, 2)

"""Every table with a time column in the third edition, computed.

The edition marks each of these tables as worked on paper, and records them
as gap G21. Each test here runs the edition's own run and compares what the
engine computes with the numbers printed in the chapter.
"""

from __future__ import annotations

from fractions import Fraction
from math import exp

import pytest

from cellmodel import (
    Alternatives,
    Approximate,
    Known,
    Run,
    T,
    U,
    Unknown,
    amol,
    left_edge,
    nothing,
    s,
)
from examples.ch01_filament import cells
from examples.ch07_functions import run as rna
from examples.ch09_histories import rates as capture
from examples.ch10_sharing import run as sharing
from examples.ch13_physics import run as physics
from examples.ch14_motion import run as motion
from examples.ch14_motion.transport import L
from examples.ch17_marker import run as marker
from examples.ch18_time import run as calcium
from examples.ch19_foundations import pump as relations
from tests.helpers import about, close, exact, number

HALF = Fraction(1, 2)


# ----- chapters 1 and 17: the filament ---------------------------------------------


@pytest.mark.parametrize(
    "run",
    [cells.cell_1, cells.cell_2, cells.equal_rates, marker.first_start, marker.edited_start, marker.equal_rates],
    ids=lambda r: r.label,
)
def test_the_paper_answers_of_chapters_1_and_17_are_computed(run: Run) -> None:
    result = run.execute()
    assert result.status == "settled"
    assert run.expectations, "the edition attached its paper answers to this run"
    for compared in result.compare():
        assert isinstance(compared.answer, Known), compared
        assert compared.agrees, compared


def test_chapter_1_table_row_by_row() -> None:
    # | Start | Read at | Capped | Added | Removed | Filament | Local pool |
    rows = [
        (cells.cell_1, 1, False, 2, 1, 5, 3),
        (cells.cell_2, 1, True, 2, 1, 5, 3),
        (cells.cell_1, 3, True, 4, 2, 6, 2),
        (cells.cell_2, 3, True, 2, 1, 5, 3),
    ]
    for run, at, capped, added, removed, filament, pool in rows:
        result = run.execute()
        assert result.value(cells.skeleton.capped, at * T) == Known(capped)
        assert result.value(cells.exchange.add.total, at * T) == Known(added * U)
        assert result.value(cells.exchange.remove.total, at * T) == Known(removed * U)
        assert result.value(cells.actin_in_F, at * T) == Known(filament * U)
        assert result.value(cells.actin_in_L, at * T) == Known(pool * U)


def test_chapter_1_a_report_at_one_and_a_half_reveals_the_growth() -> None:
    """At time 1 the inventories match and the next rates differ."""
    first, second = cells.cell_1.execute(), cells.cell_2.execute()
    assert first.value(cells.actin_in_F, 1 * T) == second.value(cells.actin_in_F, 1 * T)
    assert first.value(cells.actin_in_F, 1.5 * T) == Known(5.5 * U)
    assert second.value(cells.actin_in_F, 1.5 * T) == Known(5 * U)
    assert first.rate(cells.exchange.add, 1 * T) == Known(2 * U / T)
    assert second.rate(cells.exchange.add, 1 * T) == Known(0 * U / T)


def test_chapter_1_the_events_happen_when_the_chapter_says() -> None:
    first = cells.cell_1.execute()
    assert first.occurrences(cells.skeleton.associate) == Known((1 * T,))
    assert first.occurrences(cells.skeleton.bind_adducin) == Known((1 * T,))
    assert first.occurrences(cells.skeleton.cap) == Known((2 * T,))
    second = cells.cell_2.execute()
    assert second.occurrences(cells.skeleton.bind_adducin) == Known((0 * T,))
    assert second.occurrences(cells.skeleton.cap) == Known((1 * T,))


def test_chapter_17_join_table() -> None:
    # | Time | First start | Edited start |
    first, edited = marker.first_start.execute(), marker.edited_start.execute()
    F, holder = cells.actin_in_F, marker.marker.holder
    assert [number(first.value(F, t * T)) for t in (0, 1, 1.5, 2, 3)] == [4, 5, 5.5, 6, 6]
    assert [number(edited.value(F, t * T)) for t in (0, 1, 1.5, 2, 3)] == [4, 5, 5, 5, 5]
    assert first.occurrences(marker.marker.attach) == Known((1.5 * T,))
    assert first.value(holder, 1.5 * T, before=True) == Known(nothing)
    assert first.value(holder, 1.5 * T) == Known("E")
    assert first.value(holder, 3 * T) == Known("E"), "a later cap does not displace it"
    assert edited.occurrences(marker.marker.attach) == Known(())
    assert edited.value(holder, 3 * T) == Known(nothing)


def test_chapter_17_the_tie_at_threshold_six() -> None:
    tie = marker.tie.execute()
    assert tie.status == "open" and not tie.unique
    (finding,) = tie.findings
    assert finding.code == "unsettled-order" and finding.at == 2 * T
    assert "F.actin = 6 U" in finding.still_known and "E.capped = true" in finding.still_known
    holder = tie.value(marker.marker.holder)
    assert isinstance(holder, Alternatives) and not holder.kept_on_purpose
    assert {answer for _, answer in holder.outcomes} == {Known(nothing), Known("E")}
    # Both histories finish with the same amount and the same cap.
    assert tie.value(cells.actin_in_F) == Known(6 * U)
    assert tie.value(cells.skeleton.capped) == Known(True)

    cap_first = marker.cap_first.execute()
    assert cap_first.status == "settled"
    assert cap_first.value(marker.marker.holder) == Known(nothing)
    marker_first = marker.marker_first.execute()
    assert marker_first.status == "settled"
    assert marker_first.occurrences(marker.marker.attach) == Known((2 * T,))
    assert marker_first.value(cells.skeleton.capped) == Known(True)

    both = marker.both_kept.execute()
    assert both.status == "alternatives kept" and both.findings == ()
    kept = both.value(marker.marker.holder)
    assert isinstance(kept, Alternatives) and kept.kept_on_purpose


def test_chapter_17_replacing_the_law_or_the_trajectory() -> None:
    equal = marker.equal_rates.execute()
    assert equal.value(cells.actin_in_F) == Known(4 * U)
    assert equal.occurrences(marker.marker.attach) == Known(())
    assert equal.value(cells.exchange.add.total) == Known(2 * U), "two T of turnover"

    final_only = marker.final_amount_only.execute()
    assert final_only.status == "open"
    assert final_only.value(cells.actin_in_F, 3 * T) == Known(6 * U), "the supplied endpoint"
    assert isinstance(final_only.value(cells.actin_in_F, 1 * T), Unknown)
    assert isinstance(final_only.value(marker.marker.holder), Unknown)
    assert final_only.value(cells.skeleton.capped) == Known(True), "the skeleton is unaffected"


# ----- chapter 7: one control, two targets --------------------------------------------


def test_chapter_7_table_with_rates_held_for_one_second() -> None:
    # | Choice from 1 to 2 s | Made | Removed | Final R |
    rows = [
        (rna.no_control, "2", "1.25", "5.75"),
        (rna.scale_production, "0.5", "1.25", "4.25"),
        (rna.scale_removal, "2", "0.3125", "6.6875"),
    ]
    for run, made, removed, final in rows:
        result = run.sensed(every=1 * s).execute()
        assert result.status == "settled"
        assert result.value(rna.R, 1 * s) == Known(5 * amol)
        moved = result.transfers(rna.R, since=1 * s, until=2 * s)
        assert moved["turnover.make"] == Known(Fraction(made) * amol)
        assert moved["turnover.remove"] == Known(-Fraction(removed) * amol)
        assert result.value(rna.R) == Known(Fraction(final) * amol)
        assert result.unaccounted(rna.R) == Known(0 * amol)


def test_chapter_7_continuous_response_is_a_different_law_and_says_so() -> None:
    result = rna.no_control.execute()
    final = result.value(rna.R)
    assert isinstance(final, Approximate)
    assert about(final, 5) == round(8 - 4 * exp(-0.5), 5)


def test_chapter_7_two_controls_leave_the_rate_open() -> None:
    result = rna.two_controls.execute()
    assert [f.code for f in result.findings] == ["unsettled-control"]
    assert isinstance(result.value(rna.R), Unknown)


# ----- chapter 9: the rate equations -------------------------------------------------


def test_chapter_9_captured_probability_at_one() -> None:
    one, two = capture.one_receptor.execute(), capture.two_receptors.execute()
    assert about(one.value(capture.z), 3) == 0.264
    assert about(two.value(capture.z), 3) == 0.400
    assert about(one.value(capture.z), 6) == round(1 - 2 * exp(-1), 6)
    assert about(two.value(capture.z), 6) == round((1 - exp(-1)) ** 2, 6)
    for result in (one, two):
        total = sum(close(result.value(v), 9) for v in (capture.x, capture.y, capture.z))
        assert abs(total - 1) < 1e-8, "the laws conserve total probability"


# ----- chapter 10: two claimants ------------------------------------------------------


def test_chapter_10_table() -> None:
    # | Start and policy | Work at 1 | Stock at 1 | Work at 3 | First empty |
    third = Fraction(1, 3)
    rows = [
        (sharing.four_proportional, (4 * third, 2 * third), 2, (8 * third, 4 * third), 2),
        (sharing.two_proportional, (4 * third, 2 * third), 0, (4 * third, 2 * third), 1),
        (sharing.four_priority, (2, 0), 2, (4, 0), 2),
    ]
    for run, at_one, stock, at_three, empty in rows:
        result = run.execute()
        assert result.status == "settled"
        work = (sharing.work_1, sharing.work_2)
        assert tuple(number(result.value(w, 1 * T)) for w in work) == at_one
        assert number(result.value(sharing.supply, 1 * T)) == stock
        assert tuple(number(result.value(w, 3 * T)) for w in work) == at_three
        assert result.first_time(sharing.supply <= 0 * U) == Known(empty * T)
        assert result.unaccounted(sharing.supply) == Known(0 * U)


def test_chapter_10_without_a_policy_nothing_is_divided() -> None:
    result = sharing.no_policy.execute()
    (finding,) = result.findings
    assert finding.code == "unshared-stock" and finding.at == 0 * T
    for fact in (sharing.supply, sharing.work_1, sharing.work_2):
        assert isinstance(result.value(fact, 1 * T), Unknown)
        assert result.value(fact, 0 * T, before=True) == Known(
            (4 if fact is sharing.supply else 0) * U
        ), "the supplied start is still known"


# ----- chapter 13: one cycle, three readers ---------------------------------------------


def test_chapter_13_interval_table() -> None:
    # | Interval | X | Y | ATP left | Na inside | K inside | Net charge amount out |
    result = physics.two_seconds.sensed(every=1 * s).execute()
    assert result.status == "settled"
    pump, back = physics.pump.pump, physics.sodium_return.back
    rows = [(0, 1, 4, 2, 4, 20, 68, 2), (1, 2, 3, 2, 1, 13, 74, 1)]
    for start, end, x, y, atp, sodium, potassium, charge in rows:
        interval = {"since": start * s, "until": end * s}
        assert result.change(pump.extent, **interval) == Known(x * amol)
        assert result.change(back.extent, **interval) == Known(y * amol)
        assert result.value(physics.atp, end * s) == Known(atp * amol)
        assert result.value(physics.na_in, end * s) == Known(sodium * amol)
        assert result.value(physics.k_in, end * s) == Known(potassium * amol)
        assert result.charge_crossed(physics.surface, **interval) == Known(charge * amol)
    for product in (physics.adp, physics.phosphate, physics.proton):
        assert result.value(product) == Known(7 * amol)
    assert result.value(physics.water) == Known(93 * amol)
    assert result.rate(pump, 0 * s) == Known(4 * amol / s)
    assert result.rate(pump, 1 * s) == Known(3 * amol / s)


def test_chapter_13_zero_capacity() -> None:
    result = physics.no_capacity.sensed(every=1 * s).execute()
    assert result.value(physics.atp, 1 * s) == Known(8 * amol)
    assert result.value(physics.na_in, 1 * s) == Known(32 * amol)


# ----- chapter 14: arrival ----------------------------------------------------------------


def test_chapter_14_arrival_times() -> None:
    transport = motion.transport
    light, heavy = motion.light_load.execute(), motion.heavy_load.execute()
    assert light.occurrences(transport.arrival) == Known((2 * T,))
    assert heavy.occurrences(transport.arrival) == Known((4 * T,))
    # A process asking to use that object at 3 can act only in the first history.
    assert light.value(transport.holder, 3 * T) == Known("receiver")
    assert heavy.value(transport.holder, 3 * T) == Known(nothing)
    assert light.value(transport.velocity, 1 * T) == Known(2 * L / T)
    assert heavy.value(transport.velocity, 1 * T) == Known(1 * L / T)
    for result in (light, heavy):
        assert result.value(transport.position) == Known(4 * L), "the law ended on arrival"
        assert result.value(transport.moving) == Known(False)
        assert isinstance(result.value(transport.velocity), Unknown), "no balance holds once motion ends"


# ----- chapter 18: one calcium balance, written two ways -------------------------------------

CALCIUM = [
    # pump rate, time, P, R, C, S
    (1, 1, 1, 1, 8, 2),
    (1, 3, 3, 3, 8, 2),
    (2, 1, 2, 1.213, 7.213, 2.787),
    (2, 3, 6, 4.446, 6.446, 3.554),
]


def test_chapter_18_table_as_two_transfers() -> None:
    runs = {1: calcium.unphosphorylated.execute(), 2: calcium.edited.execute()}
    for rate, time, pumped, returned, cytoplasm, reticulum in CALCIUM:
        result = runs[rate]
        assert result.status == "settled"
        at = time * T
        assert close(result.value(calcium.pump.pump.total, at)) == pumped
        assert close(result.value(calcium.back.back.total, at)) == returned
        assert close(result.value(calcium.C, at)) == cytoplasm
        assert close(result.value(calcium.S, at)) == reticulum
    # With v = 1 nothing a rate reads is changing, so the answer is exact.
    assert runs[1].value(calcium.S, 3 * T) == Known(2 * U)
    assert isinstance(runs[2].value(calcium.S, 3 * T), Approximate)
    assert about(runs[2].value(calcium.S, 3 * T), 6) == round(4 - 2 * exp(-1.5), 6)


def test_chapter_18_table_as_relations() -> None:
    runs = {1: calcium.rate_one.execute(), 2: calcium.rate_two.execute()}
    for rate, time, pumped, returned, cytoplasm, reticulum in CALCIUM:
        result = runs[rate]
        at = time * T
        assert close(result.value(calcium.P, at)) == pumped
        assert close(result.value(calcium.R, at)) == returned
        assert close(result.value(calcium.C_, at)) == cytoplasm
        assert close(result.value(calcium.S_, at)) == reticulum
    assert runs[2].value(calcium.P, 3 * T) == Known(6 * U), "dP/dt = v reads nothing that moves"


def test_chapter_18_the_two_descriptions_agree_over_the_whole_table() -> None:
    transfers, laws = calcium.edited.execute(), calcium.rate_two.execute()
    for time in (0.5, 1, 1.7, 2, 3):
        at = time * T
        pairs = [
            ("pump.pump.total", "P"),
            ("return.back.total", "R"),
            ("C.calcium", "C"),
            ("S.calcium", "S"),
        ]
        for as_transfer, as_relation in pairs:
            assert close(transfers.value(as_transfer, at), 6) == close(laws.value(as_relation, at), 6)


def test_chapter_18_each_holding_is_accounted_for_by_its_transfers() -> None:
    """The check that caught the submitted row: 6 pumped, 4.446 returned, so S gained 1.554."""
    result = calcium.edited.execute()
    moved = result.transfers(calcium.S)
    assert close(moved["pump.pump"]) == 6 and close(moved["return.back"]) == -4.446
    assert close(result.change(calcium.S)) == 1.554
    assert close(result.unaccounted(calcium.S), 9) == 0
    assert close(result.unaccounted(calcium.C), 9) == 0


# ----- chapter 19: does the simulator need a step? ---------------------------------------------


def test_chapter_19_continuous_response() -> None:
    pump = relations.pump
    result = relations.two_seconds.execute()
    assert about(result.value(pump.A), 5) == 1.85222
    assert about(result.value(pump.N), 5) == 15.55667
    assert result.value(pump.Y) == Known(4 * amol)
    # The check a reader can make without knowing the method: A − 8 + 4 ln(A/8) = −6t.
    from math import log

    a = about(result.value(pump.A), 9)
    assert abs(a - 8 + 4 * log(a / 8) + 12) < 1e-7


def test_chapter_19_step_table() -> None:
    # | Step in s | Fresh every step, Na inside at 2 | Sensed once per second |
    table: list[tuple[Fraction, float]] = [
        (Fraction(1), 13.000),
        (HALF, 14.393),
        (HALF / 2, 15.002),
        (HALF / 4, 15.286),
        (Fraction(1, 256), 15.548),
    ]
    N = relations.pump.N
    for step, fresh in table:
        method = left_edge(step * s)
        every_step = relations.two_seconds.solved_by(method).execute()
        answer = every_step.value(N)
        assert isinstance(answer, Approximate) and "numerical steps" in answer.method
        assert about(answer) == fresh
        sensed = relations.two_seconds.sensed(every=1 * s).solved_by(method).execute()
        assert sensed.value(N) == Known(13 * amol), "a finer step keeps the one-second schedule"


def test_chapter_19_the_same_table_from_the_pump_chapters_own_components() -> None:
    for step, fresh in [(Fraction(1), 13.000), (HALF, 14.393), (HALF / 2, 15.002)]:
        result = physics.two_seconds.solved_by(left_edge(step * s)).execute()
        assert about(result.value(physics.na_in)) == fresh
    assert about(physics.two_seconds.execute().value(physics.na_in), 4) == 15.5567


def test_chapter_19_an_observation_at_0_4_s_does_neither_job() -> None:
    """A report between two sensing instants refreshes no rate and schedules no sample."""
    from cellmodel import at

    sensed = relations.two_seconds.sensed(every=1 * s)
    plain_run = sensed.execute()
    import dataclasses

    watched = dataclasses.replace(
        sensed, observations=(at(0.4 * s, relations.pump.N), at(1.3 * s, relations.pump.N))
    ).execute()
    assert watched.value(relations.pump.N) == plain_run.value(relations.pump.N) == Known(13 * amol)
    assert watched.value(relations.pump.N, 0.4 * s) == Known((30 - 0.4 * 10) * amol)

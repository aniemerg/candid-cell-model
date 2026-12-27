"""What a workflow Step does with one run, and the report it writes, tested without Process Bigraph.

The Step's own work is three things: execute the run, ask the observer, write the report. None of
them needs the workflow framework, so these tests run in the default environment. The tests that
start a workflow are in ``test_bigraph.py`` and ``test_bigraph_tables.py`` and need the extra.
"""

from __future__ import annotations

import importlib
import json
import pkgutil
from collections.abc import Callable
from dataclasses import replace
from unittest.mock import patch

import pytest

import examples
from cellmodel import (
    Alternatives,
    Approximate,
    ExecutionUnavailable,
    Inapplicable,
    Known,
    Result,
    Run,
    T,
    U,
    Unknown,
)
from cellmodel.bigraph import Experiment, Report, _execute, register_experiments
from examples.ch01_filament import cells
from examples.ch17_marker import run as marker
from examples.ch19_foundations import several
from runs import tables


def _carried(name: str, experiment: Experiment) -> Report:
    """The report as a later Step reads it: executed, observed, written and read back."""
    written = _execute(name, experiment)
    read = Report.from_json(written.to_json(), expected=name)
    assert read == written
    return read


def _every_question(result: Result) -> dict[str, object]:
    """Four kinds of question of every fact. Not every fact takes every kind."""
    answers: dict[str, object] = {}
    for key in result.run.model.facts():
        questions: dict[str, Callable[[], object]] = {
            "value": lambda: result.value(key),
            "rate": lambda: result.rate(key),
            "change": lambda: result.change(key),
            "transfers": lambda: result.transfers(key),
        }
        for kind, ask in questions.items():
            try:
                answers[f"{key} {kind}"] = ask()
            except (TypeError, ValueError, KeyError):
                continue
    return answers


def _example_runs() -> dict[str, Run]:
    found: dict[str, Run] = {}
    for info in pkgutil.walk_packages(examples.__path__, "examples."):
        for name, value in vars(importlib.import_module(info.name)).items():
            if isinstance(value, Run) and not any(value is other for other in found.values()):
                found[f"{info.name}.{name}"] = value
    return found


def _marker(result: Result) -> dict[str, object]:
    return {"amount": result.value(cells.actin_in_F), "holder": result.value(marker.marker.holder)}


def test_every_run_in_the_example_files_is_reported_as_it_answers_directly() -> None:
    runs = _example_runs()
    timed = {name: run for name, run in runs.items() if run.until is not None}
    assert len(timed) >= 30 and len(runs) - len(timed) == 4

    statuses: set[str] = set()
    kinds: list[type] = []
    for name, run in timed.items():
        direct = run.execute()
        report = _carried(name, Experiment(run, _every_question))
        assert report.status == direct.status
        assert (report.start, report.until) == (direct.start, direct.until)
        assert report.labels == tuple(history.label for history in direct.histories)
        assert report.findings == direct.findings
        assert dict(report.answers) == _every_question(direct)
        statuses.add(report.status)
        kinds.extend(type(answer) for answer in report.answers.values())

    assert statuses == {"settled", "open", "alternatives kept"}
    assert len(kinds) > 500
    assert {Known, Approximate, Unknown, Alternatives, Inapplicable, dict} == set(kinds)


def test_every_open_run_of_the_results_page_keeps_its_findings_and_what_is_still_known() -> None:
    codes: set[str] = set()
    both = 0
    for item in tables.open_runs():
        direct = item.result
        report = _carried(item.run, Experiment(direct.run, _every_question))
        assert report.status == direct.status != "settled"
        assert report.findings == direct.findings
        assert dict(report.answers) == _every_question(direct)
        codes.update(finding.code for finding in report.findings)
        found = {type(answer) for answer in report.answers.values()}
        both += Known in found and Unknown in found
    assert len(codes) == 6
    # An open run is not an empty one. In three of them a known value travels beside an unknown one.
    assert both == 3


def test_every_question_the_worked_tables_ask_has_the_same_answer_in_a_report() -> None:
    execute = Run.execute
    experiments: dict[str, Experiment] = {}
    direct: dict[str, dict[str, object]] = {}

    class Recorded:
        """Stands in for a result: answers each question and keeps it for the observer."""

        def __init__(self, key: str, native: Result) -> None:
            self.key, self.native = key, native
            self.queries: dict[str, Callable[[Result], object]] = {}

        def __getattr__(self, method: str) -> Callable[..., object]:
            def read(*args: object, **kwargs: object) -> object:
                name = f"{len(self.queries)}.{method}"
                self.queries[name] = lambda result: getattr(result, method)(*args, **kwargs)
                direct[self.key][name] = self.queries[name](self.native)
                return direct[self.key][name]

            return read

    def record(run: Run) -> Recorded:
        key = str(len(experiments))
        direct[key] = {}
        recorded = Recorded(key, execute(run))
        experiments[key] = Experiment(
            run, lambda result: {name: query(result) for name, query in recorded.queries.items()}
        )
        return recorded

    with patch.object(Run, "execute", record):
        tables.tables()

    assert len(experiments) == 35
    for key, experiment in experiments.items():
        assert dict(_carried(key, experiment).answers) == direct[key]
    assert sum(len(answers) for answers in direct.values()) > 130


def test_a_refused_run_is_a_report_of_its_findings_and_the_observer_is_not_asked() -> None:
    def forbidden(result: Result) -> dict[str, object]:
        raise AssertionError("There is no result to observe.")

    report = _carried("bad", Experiment(replace(cells.cell_1, start={}), forbidden))
    assert report.status == "refused"
    assert {finding.code for finding in report.findings} == {"missing-start"}
    assert report.start is None and report.until is None
    assert not report.labels and not report.answers


def test_an_observer_that_fails_is_not_a_refusal() -> None:
    def broken(result: Result) -> dict[str, object]:
        raise RuntimeError("failed observation")

    with pytest.raises(RuntimeError, match="failed observation"):
        _execute("bad", Experiment(marker.tie, broken))
    with pytest.raises(TypeError, match="mapping"):
        _execute("bad", Experiment(marker.tie, lambda result: [result.value(cells.actin_in_F)]))  # type: ignore[arg-type,return-value]
    # A whole result is not an answer. The observer chooses the questions.
    with pytest.raises(TypeError, match="Unsupported observation"):
        _execute("bad", Experiment(marker.tie, lambda result: {"run": result.run})).to_json()


def test_a_run_with_no_clock_is_turned_away_before_any_run_starts() -> None:
    """Found in review. ``execute`` raises for such a run, part way through a batch.

    The batch then stopped, and the reports of the runs that had finished were lost.
    """
    calls: list[str] = []

    def observe(result: Result) -> dict[str, object]:
        calls.append(result.run.label)
        return _marker(result)

    assert several.with_equal.until is None
    with pytest.raises(ExecutionUnavailable, match="no clock"):
        several.with_equal.execute()
    batch = {
        "first": Experiment(marker.tie, observe),
        "no clock": Experiment(several.with_equal, observe),
    }
    # The check comes before the core is touched, so no workflow core is needed to see it.
    with pytest.raises(ValueError, match="'no clock' has no clock"):
        register_experiments(object(), batch)
    assert not calls
    with pytest.raises(TypeError, match="Expected an Experiment"):
        register_experiments(object(), {"run": marker.tie})  # type: ignore[dict-item]
    with pytest.raises(ValueError, match="nonempty"):
        register_experiments(object(), {"": Experiment(marker.tie, observe)})
    with pytest.raises(ValueError, match="nonempty"):
        register_experiments(object(), {})


def test_a_report_says_whose_it_is_and_a_crossed_wire_is_caught() -> None:
    payload = _execute("tie", Experiment(marker.tie, _marker)).to_json()
    report = Report.from_json(payload)
    assert report.name == "tie" and report.status == "open" and len(report.labels) == 2
    assert report.answers["amount"] == Known(6 * U)
    assert isinstance(report.answers["holder"], Alternatives)
    assert Report.from_json(payload, expected="tie") == report
    with pytest.raises(ValueError, match="Expected experiment 'cap first', received 'tie'"):
        Report.from_json(payload, expected="cap first")
    # The same report is the same text, whatever order the observer answered in.
    turned = Experiment(marker.tie, lambda result: dict(reversed(_marker(result).items())))
    assert _execute("tie", turned).to_json() == payload


def test_a_report_that_contradicts_itself_is_not_read() -> None:
    valid = _execute("run", Experiment(marker.tie, _marker))
    settled = _execute("run", Experiment(marker.cap_first, _marker))
    refused = _execute("run", Experiment(replace(cells.cell_1, start={}), _marker))
    assert (valid.status, settled.status, refused.status) == ("open", "settled", "refused")
    for altered in (
        replace(valid, status="refused"),
        replace(valid, status="settled"),
        replace(valid, status="alternatives kept"),
        replace(valid, labels=()),
        replace(valid, start=10 * T),
        replace(valid, start=None),
        replace(valid, name=""),
        replace(settled, status="open"),
        replace(settled, labels=("one", "two")),
        replace(refused, findings=()),
        replace(refused, answers={"amount": Known(6 * U)}),
        replace(refused, labels=("one",)),
        replace(refused, status="settled"),
    ):
        with pytest.raises(ValueError):
            Report.from_json(altered.to_json())

    version, body = json.loads(valid.to_json())
    for other in (
        {key: value for key, value in body.items() if key != "labels"},
        {**body, "extra": None},
        {**body, "answers": ["tuple"]},
        {**body, "labels": ["tuple", 1]},
        {**body, "findings": ["tuple", "not a finding"]},
        ["tuple"],
        None,
    ):
        with pytest.raises(ValueError):
            Report.from_json(json.dumps([version, other]))
    with pytest.raises(ValueError, match="version"):
        Report.from_json(json.dumps(["cellmodel.observations.0", body]))
    with pytest.raises(ValueError):
        Report.from_json("not a report")

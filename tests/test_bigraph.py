"""One complete Candid run per workflow Step, with a report for the next Step."""

from __future__ import annotations

from dataclasses import replace

import pytest

pb = pytest.importorskip("process_bigraph", reason="Install the bigraph extra for workflow tests.")

from cellmodel import Alternatives, Known, Result, T, U, Unknown
from cellmodel.bigraph import Experiment, Report, register_experiments, run_experiments
from examples.ch01_filament import cells
from examples.ch10_sharing import run as sharing
from examples.ch17_marker import run as marker


def _marker(result: Result) -> dict[str, object]:
    return {
        "amount": result.value(cells.actin_in_F),
        "holder": result.value(marker.marker.holder),
        "before": result.value(cells.skeleton.capped, 2 * T, before=True),
        "after": result.value(cells.skeleton.capped, 2 * T),
    }


def test_parallel_and_reordered_experiments_keep_each_answer_and_finding() -> None:
    jobs = {
        "global_time": Experiment(marker.tie, _marker),
        "both kept": Experiment(marker.both_kept, _marker),
        "cap/first": Experiment(marker.cap_first, _marker),
        "no policy": Experiment(sharing.no_policy, lambda r: {"work": r.value("first.work")}),
    }
    reports = run_experiments(jobs)
    assert list(reports) == list(jobs)
    assert run_experiments(dict(reversed(jobs.items())), workers=2) == reports
    for name, job in jobs.items():
        direct = job.run.execute()
        report = reports[name]
        assert report.name == name
        assert report.status == direct.status
        assert (report.start, report.until) == (direct.start, direct.until)
        assert report.labels == tuple(h.label for h in direct.histories)
        assert report.findings == direct.findings
        assert report.answers == job.observe(direct)

    tie = reports["global_time"]
    assert tie.status == "open" and len(tie.labels) == 2
    assert tie.answers["amount"] == Known(6 * U)
    assert isinstance(tie.answers["holder"], Alternatives)
    assert tie.answers["before"] == Known(False)
    assert tie.answers["after"] == Known(True)
    assert reports["both kept"].status == "alternatives kept"
    assert reports["cap/first"].status == "settled"
    assert isinstance(reports["no policy"].answers["work"], Unknown)


def test_refusal_has_no_answers_and_does_not_stop_the_other_job() -> None:
    def forbidden(result: Result) -> dict[str, object]:
        raise AssertionError("No result to observe")

    bad = replace(cells.cell_1, start={})
    reports = run_experiments({
        "bad": Experiment(bad, forbidden),
        "ok": Experiment(marker.tie, _marker),
    })
    refused = reports["bad"]
    assert refused.status == "refused"
    assert {finding.code for finding in refused.findings} == {"missing-start"}
    assert refused.start is refused.until is None
    assert not refused.answers and not refused.labels
    assert reports["ok"].answers["amount"] == Known(6 * U)


def test_observer_errors_are_not_model_refusals() -> None:
    def broken(result: Result) -> dict[str, object]:
        raise RuntimeError("failed observation")

    with pytest.raises(RuntimeError, match="failed observation"):
        run_experiments({"bad": Experiment(marker.tie, broken)})
    with pytest.raises(TypeError, match="Unsupported observation"):
        run_experiments({"bad": Experiment(marker.tie, lambda r: {"run": r.run})})


def test_custom_workflow_consumes_one_report_without_advancing_its_clock() -> None:
    core = pb.allocate_core(strict=True)
    calls = []

    def observe(result: Result) -> dict[str, object]:
        calls.append(result.until)
        return _marker(result)

    registry = {"tie": Experiment(marker.tie, observe)}
    register_experiments(core, registry, name="Marker")
    with pytest.raises(ValueError, match="unused"):
        register_experiments(core, registry, name="Marker")
    registry.clear()

    def update_read(state: dict[str, str]) -> dict[str, str]:
        report = Report.from_json(state["report"], expected="tie")
        return {"status": report.status}

    reader = pb.as_step(inputs={"report": "string"}, outputs={"status": "overwrite[string]"})(update_read)
    core.register_link("Read", reader)
    document = {
        "request": "tie",
        "read": {
            "_type": "step", "address": "local:Read",
            "inputs": {"report": ["output"]}, "outputs": {"status": ["status"]},
        },
        "run": {
            "_type": "step", "address": "local:Marker",
            "inputs": {"experiment": ["request"]}, "outputs": {"report": ["output"]},
        },
    }
    graph = pb.Composite(
        {"state": document, "orchestration": "workflow", "check_updates": "raise"}, core=core
    )
    graph.run(0.0)
    assert graph.state["global_time"] == 0
    assert calls == [marker.tie.until]
    assert graph.state["status"] == "open"
    payload = graph.serialize_state()["output"]
    assert Report.from_json(payload).answers["amount"] == Known(6 * U)
    with pytest.raises(ValueError, match="Expected experiment"):
        Report.from_json(payload, expected="cap first")


def test_bad_requests_and_invalid_reports_fail() -> None:
    with pytest.raises(ValueError, match="positive"):
        run_experiments({"run": Experiment(marker.tie, _marker)}, workers=0)
    with pytest.raises(ValueError, match="nonempty"):
        run_experiments({"": Experiment(marker.tie, _marker)})
    valid = run_experiments({"run": Experiment(marker.tie, _marker)})["run"]
    for altered in (
        replace(valid, status="refused"),
        replace(valid, status="settled"),
        replace(valid, labels=()),
        replace(valid, start=10 * T),
    ):
        with pytest.raises(ValueError):
            Report.from_json(altered.to_json())

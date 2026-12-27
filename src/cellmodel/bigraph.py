"""Run independent Candid experiments as local Process Bigraph Steps.

One Step executes one complete run. Physical time belongs to Candid. The
workflow passes a name in and a report out. The run and its observation
function stay with the core on which they were registered.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, fields
from importlib import import_module
from types import ModuleType
from typing import Any

from cellmodel import _bigraph_codec
from cellmodel.model import Diagnostic, ExecutionRefused, Run
from cellmodel.result import Result
from cellmodel.units import Quantity

__all__ = ["Experiment", "Report", "register_experiments", "run_experiments"]


def _framework() -> ModuleType:
    try:
        return import_module("process_bigraph")
    except ModuleNotFoundError as error:
        if error.name != "process_bigraph":
            raise
        raise ModuleNotFoundError("Install cellmodel[bigraph] to run a Process Bigraph workflow.") from error


@dataclass(frozen=True)
class Experiment:
    """A complete run and the questions to ask of its result."""

    run: Run
    observe: Callable[[Result], Mapping[str, object]]


@dataclass(frozen=True)
class Report:
    """Selected observations, including those still known when the run is open.

    A refused run has findings but no physical time span, histories or answers.
    """

    name: str
    status: str
    start: Quantity | None
    until: Quantity | None
    labels: tuple[str, ...]
    findings: tuple[Diagnostic, ...]
    answers: Mapping[str, object]

    def to_json(self) -> str:
        """Write a versioned report for a Process Bigraph string store."""
        return _bigraph_codec.dumps({f.name: getattr(self, f.name) for f in fields(self)})

    @classmethod
    def from_json(cls, payload: str, *, expected: str | None = None) -> Report:
        """Read a trusted local report. Pass the expected name to catch crossed wires."""
        data = _bigraph_codec.loads(payload)
        if not isinstance(data, dict) or data.keys() != {f.name for f in fields(cls)}:
            raise ValueError("Expected a Candid experiment report.")
        report = cls(**data)
        if expected is not None and report.name != expected:
            raise ValueError(f"Expected experiment {expected!r}, received {report.name!r}.")
        if (
            not isinstance(report.name, str)
            or not report.name
            or not isinstance(report.answers, dict)
            or not isinstance(report.labels, tuple)
            or not all(isinstance(label, str) for label in report.labels)
            or not isinstance(report.findings, tuple)
            or not all(isinstance(d, Diagnostic) for d in report.findings)
        ):
            raise ValueError("Invalid Candid report fields.")
        if report.status == "refused":
            if (not report.findings or report.start is not None or report.until is not None
                    or report.labels or report.answers):
                raise ValueError("A refused run has findings and no trajectory.")
            return report
        if (
            not report.labels
            or not isinstance(report.start, Quantity)
            or not isinstance(report.until, Quantity)
            or report.start.unit != report.until.unit
            or report.until < report.start
        ):
            raise ValueError("Expected histories and a valid time span.")
        status = "open" if report.findings else "settled" if len(report.labels) == 1 else "alternatives kept"
        if report.status != status:
            raise ValueError("Run status disagrees with the findings or histories.")
        return report


def _execute(name: str, experiment: Experiment) -> Report:
    try:
        result = experiment.run.execute()
    except ExecutionRefused as error:
        return Report(name, "refused", None, None, (), error.findings, {})
    answers = experiment.observe(result)
    if not isinstance(answers, Mapping):
        raise TypeError("An observer must return a mapping of names to answers.")
    return Report(
        name, result.status, result.start, result.until,
        tuple(h.label for h in result.histories), result.findings, answers,
    )


def _complete(experiments: Mapping[str, Experiment]) -> dict[str, Experiment]:
    """The experiments by name, each one a run that can be taken to its end.

    Checked before any run starts. A run with no clock would otherwise stop
    the batch part way, and the reports of the runs before it would be lost.
    """
    registry = dict(experiments)
    if not registry or any(not isinstance(key, str) or not key for key in registry):
        raise ValueError("Supply experiments with nonempty string names.")
    for key, experiment in registry.items():
        if not isinstance(experiment, Experiment):
            raise TypeError(f"Expected an Experiment for {key!r}, got {type(experiment).__name__}.")
        if experiment.run.until is None:
            raise ValueError(
                f"Experiment {key!r} has no clock. A Step executes a complete run: give the run until=."
            )
    return registry


def register_experiments(
    core: Any, experiments: Mapping[str, Experiment], *, name: str = "CandidExperiment"
) -> None:
    """Register a Step on a Process Bigraph core for use in a larger workflow.

    Wire its ``experiment`` input to a string naming a registered experiment
    and its ``report`` output to an overwrite string store. A consumer reads
    the store with ``Report.from_json``. Use a distinct Step name per registry.
    A run with no clock is turned away here, before any run starts.
    """
    registry = _complete(experiments)
    if not name or name in core.link_registry:
        raise ValueError(f"Expected an unused Step name, got {name!r}.")

    def update_experiment(state: dict[str, str]) -> dict[str, str]:
        key = state["experiment"]
        if key not in registry:
            raise KeyError(f"Unregistered Candid experiment {key!r}.")
        return {"report": _execute(key, registry[key]).to_json()}

    step = _framework().as_step(
        inputs={"experiment": "string"}, outputs={"report": "overwrite[string]"}, name=name
    )(update_experiment)
    core.register_link(name, step)


def run_experiments(
    experiments: Mapping[str, Experiment], *, workers: int = 1
) -> dict[str, Report]:
    """Run a batch once, returning reports in input order.

    More than one worker opts into threads. The runs and observation functions
    must then be independent and thread-safe. Only a model refusal becomes a
    refused report. Observer, transport and framework errors propagate.
    """
    if type(workers) is not int or workers < 1:
        raise ValueError("The number of workers must be a positive integer.")
    framework = _framework()
    core = framework.allocate_core(strict=True)
    jobs = dict(experiments)
    register_experiments(core, jobs)
    # Names are values, never store paths. Even a job named global_time is safe.
    document: dict[str, object] = {}
    for i, key in enumerate(jobs):
        document[f"request{i}"] = key
        document[f"run{i}"] = {
            "_type": "step",
            "address": "local:CandidExperiment",
            "inputs": {"experiment": [f"request{i}"]},
            "outputs": {"report": [f"report{i}"]},
        }
    workflow = framework.Composite(
        {
            "state": document, "orchestration": "workflow", "check_updates": "raise",
            "parallel_steps": workers > 1, "parallel_workers": workers,
        },
        core=core,
    )
    workflow.run(0.0)
    state = workflow.serialize_state()
    return {
        key: Report.from_json(state[f"report{i}"], expected=key) for i, key in enumerate(jobs)
    }

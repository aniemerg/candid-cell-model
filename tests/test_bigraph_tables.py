"""Ask every question in the worked tables through a Process Bigraph experiment."""

from __future__ import annotations

from collections.abc import Callable
from itertools import count
from unittest.mock import patch

import pytest

pytest.importorskip("process_bigraph")

from cellmodel import Result, Run
from cellmodel.bigraph import Experiment, run_experiments
from runs import tables


class _Reads:
    """Forward each Result method to a recorder or a reader of transported answers."""

    def __init__(self, read: Callable[..., object]) -> None:
        self._read = read

    def __getattr__(self, method: str) -> Callable[..., object]:
        return lambda *args, **kwargs: self._read(method, *args, **kwargs)


def test_all_worked_tables_from_experiment_reports() -> None:
    # Let the tables specify their own runs, observations and subsequent arithmetic.
    execute = Run.execute
    experiments: dict[str, Experiment] = {}
    direct: dict[str, dict[str, object]] = {}

    def record(run: Run) -> _Reads:
        key = str(len(experiments))
        native = execute(run)
        direct[key] = {}
        queries: dict[str, Callable[[Result], object]] = {}

        def read(method: str, *args: object, **kwargs: object) -> object:
            def query(result: Result) -> object:
                return getattr(result, method)(*args, **kwargs)

            name = f"{len(queries)}.{method}"
            queries[name] = query
            direct[key][name] = query(native)
            return direct[key][name]

        def observe(result: Result) -> dict[str, object]:
            return {name: query(result) for name, query in queries.items()}

        experiments[key] = Experiment(run, observe)
        return _Reads(read)

    with patch.object(Run, "execute", record):
        expected = tables.tables()

    reports = run_experiments(experiments)
    assert len(experiments) == 35
    remaining = {key: dict(report.answers) for key, report in reports.items()}
    assert remaining == direct
    order = iter(experiments)

    # Rebuild the rows solely from the reports, consuming each observation once.
    def replay(run: Run) -> _Reads:
        key = next(order)
        assert run.label == experiments[key].run.label
        index = count()
        return _Reads(lambda method, *args, **kwargs: remaining[key].pop(f"{next(index)}.{method}"))

    with patch.object(Run, "execute", replay):
        actual = tables.tables()

    assert next(order, None) is None and not any(remaining.values())
    assert actual == expected
    rows = [row for table in actual for row in table.rows]
    assert len(rows) == 139
    assert all(row.agrees for row in rows)

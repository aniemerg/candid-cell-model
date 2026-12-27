"""RESULTS.md is generated, current, and cites the edition's own numbers."""

from __future__ import annotations

import subprocess
import sys

import pytest

import runs
from runs import tables

FOUND = tables.tables()
ROWS = [(table, row) for table in FOUND for row in table.rows]


def test_the_results_page_is_up_to_date() -> None:
    assert tables.RESULTS.read_text() == tables.render(), "run: uv run python -m runs.tables"


@pytest.mark.parametrize(("table", "row"), ROWS, ids=[f"ch{t.chapter}: {r.what}" for t, r in ROWS])
def test_each_computed_value_agrees_with_the_paper_value(table: tables.Table, row: tables.Row) -> None:
    assert row.agrees, f"paper {row.paper}, computed {row.computed}"


def test_every_chapter_with_a_table_over_time_is_covered() -> None:
    assert {table.chapter for table in FOUND} == {1, 7, 9, 10, 13, 14, 17, 18, 19}
    assert len(ROWS) >= 130


@pytest.mark.parametrize("table", [t for t in FOUND if t.printed], ids=lambda t: t.title)
def test_each_paper_value_is_printed_on_the_page_it_is_cited_from(table: tables.Table) -> None:
    if not runs.edition_is_here():
        pytest.skip("The third edition's pages are not in this checkout, so this paper value is not compared with its page.")
    page = (runs.EDITION / table.page).read_text()
    for row in table.rows:
        assert row.paper in page, f"{row.paper!r} is not on {table.page}"


def test_a_wrong_paper_value_would_be_caught() -> None:
    row = ROWS[0][1]
    for wrong in ("Maybe", "17", "0.5"):
        assert not tables.Row(row.what, wrong, row.answer).agrees
    approximate = next(r for _, r in ROWS if r.paper == "1.213")
    assert not tables.Row("returned R", "1.214", approximate.answer).agrees
    assert not tables.Row("returned R", "1.2132", approximate.answer).agrees


def test_the_engine_stops_where_the_edition_stops() -> None:
    found = {item.run: item for item in tables.open_runs()}
    codes = {name: item.finding for name, item in found.items()}
    assert codes == {
        "ch07 `run.two_controls`": "unsettled-control",
        "ch10 `run.no_policy`": "unshared-stock",
        "ch17 `run.tie`": "unsettled-order",
        "ch17 `run.both_kept`": "none",
        "ch17 `run.final_amount_only`": "depends-on-unknown",
        "ch18 `run.edited`, C starts at 1 U": "no-continuation",
        "ch13 `run.two_seconds`, run to 3 s": "overdrawn-stock",
    }
    statuses = {item.result.status for item in found.values()}
    assert statuses == {"open", "alternatives kept"}, "none of these may be reported as settled"


def test_the_command_line_runs_an_edition_example() -> None:
    def call(*arguments: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, "-m", "runs", *arguments],
            cwd=runs.HERE.parent,
            capture_output=True,
            text=True,
            check=False,
        )

    settled = call("examples.ch01_filament.cells", "cell_1")
    assert settled.returncode == 0 and "2 T        skeleton.cap: E.capped = true" in settled.stdout
    still_open = call("examples.ch17_marker.run", "tie")
    assert still_open.returncode == 1 and "unsettled-order" in still_open.stdout
    sensed = call("examples.ch13_physics.run", "two_seconds", "--sensed", "1")
    assert sensed.returncode == 0 and "inside.Na = 13 amol" in sensed.stdout
    stepped = call("examples.ch19_foundations.pump", "two_seconds", "--step", "1/4")
    assert "pump.N = about 15.001837 amol" in stepped.stdout
    described = call("examples.ch17_marker.run", "tie", "--describe")
    assert described.returncode == 0 and "Nothing was executed." in described.stdout
    listed = call("examples.ch10_sharing.run")
    assert "no_policy" in listed.stdout and listed.returncode == 0
    missing = call("examples.ch10_sharing.run", "absent")
    assert missing.returncode == 2
    no_clock = call("examples.ch19_foundations.several", "two_authors")
    assert no_clock.returncode == 2 and "no clock" in no_clock.stdout

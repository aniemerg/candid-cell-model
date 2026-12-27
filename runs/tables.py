"""Every table over time in the third edition, computed, beside the paper value.

    uv run python -m runs.tables            rewrite RESULTS.md
    uv run python -m runs.tables --check    fail if RESULTS.md is out of date or a row differs

The third edition worked each of these tables on paper and recorded that its
package does not compute them. Here each one is produced by executing the
edition's own run. A paper value is written as the edition prints it, and a
test checks that it appears on the page it is cited from.
"""

from __future__ import annotations

import sys
from collections.abc import Iterator
from dataclasses import dataclass, replace
from fractions import Fraction

import runs
from cellmodel import (
    Alternatives,
    Answer,
    Approximate,
    Known,
    Nothing,
    Quantity,
    Result,
    Run,
    T,
    U,
    Unknown,
    amol,
    at,
    left_edge,
    s,
    shown,
)
from cellmodel.result import Reading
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
from runs import moving_receiver

RESULTS = runs.HERE.parent / "RESULTS.md"

FRACTIONS = {"½": Fraction(1, 2), "¼": Fraction(1, 4), "⅛": Fraction(1, 8)}
WORDS: dict[str, object] = {
    "Yes": True,
    "No": False,
    "never": (),
    "seven": Fraction(7),
    "eight": Fraction(8),
}

WITHIN = Fraction(1, 10**6)
"""How far an approximate answer may sit from a paper value printed without decimals."""


def paper_value(text: str) -> object:
    """Read a value as the edition prints it: 5½, 4/3, 13.000, Yes, never, or a name."""
    if text in WORDS:
        return WORDS[text]
    if text and text[-1] in FRACTIONS:
        return Fraction(text[:-1] or 0) + FRACTIONS[text[-1]]
    try:
        return Fraction(text)
    except ValueError:
        return text


@dataclass(frozen=True)
class Row:
    """One value the edition states, and the answer the engine gave for it."""

    what: str
    paper: str
    answer: Answer[Reading]
    unit: str = ""

    @property
    def decimals(self) -> int | None:
        return len(self.paper.split(".")[1]) if "." in self.paper else None

    @property
    def computed(self) -> str:
        answer = self.answer
        if isinstance(answer, (Known, Approximate)) and isinstance(answer.value, Quantity):
            number = answer.value.value
            if isinstance(answer, Known):
                return _plain(number)
            return f"about {float(number):.{max(6, (self.decimals or 0) + 2)}f}"
        if isinstance(answer, (Known, Approximate)) and isinstance(answer.value, tuple):
            times = ", ".join(_plain(t.value) for t in answer.value)
            return ("about " if isinstance(answer, Approximate) else "") + (times or "never")
        return shown(answer)

    @property
    def agrees(self) -> bool:
        expected, answer = paper_value(self.paper), self.answer
        if not isinstance(answer, (Known, Approximate)):
            return False
        value, exact = answer.value, isinstance(answer, Known)
        if isinstance(value, tuple):
            if expected == ():
                return value == ()
            return len(value) == 1 and _matches(value[0].value, expected, self.decimals, exact)
        if isinstance(value, Quantity):
            return _matches(value.value, expected, self.decimals, exact)
        if isinstance(value, Nothing):
            return expected == "nothing"
        return value == expected


def _matches(number: Fraction, expected: object, decimals: int | None, exact: bool) -> bool:
    """An exact answer must equal the paper value, or round to it at the precision printed."""
    if not isinstance(expected, Fraction):
        return False
    if number == expected:
        return True
    if decimals is not None:
        return round(number, decimals) == expected
    return not exact and abs(number - expected) <= WITHIN * max(Fraction(1), abs(expected))


def _plain(number: Fraction) -> str:
    if number.denominator == 1:
        return str(number.numerator)
    if number.denominator in (2, 4, 5, 8, 10, 16, 20, 25, 40, 50, 80, 100, 10000):
        return str(float(number))
    return f"{number.numerator}/{number.denominator}"


@dataclass(frozen=True)
class Open:
    """A run the edition leaves open, and the finding the engine reports for it."""

    run: str
    edition: str
    result: Result

    @property
    def finding(self) -> str:
        return ", ".join(sorted({f.code for f in self.result.findings})) or "none"

    @property
    def when(self) -> str:
        times = sorted({f.at.value for f in self.result.findings if f.at is not None})
        unit = self.result.until.unit
        return ", ".join(shown(Quantity(t, unit), exact=float(t).is_integer() or t.denominator < 1000) for t in times)

    @property
    def kept(self) -> str:
        if self.result.unique:
            return "one history"
        return f"{len(self.result.histories)} histories"


@dataclass(frozen=True)
class Table:
    chapter: int
    page: str
    title: str
    how: str
    rows: tuple[Row, ...]
    printed: bool = True
    """Whether every paper value appears on the page as written here."""


def _chapter_1() -> Iterator[Table]:
    rows: list[Row] = []
    for start, run in (("Separate", cells.cell_1), ("Associated", cells.cell_2)):
        result = run.execute()
        for time, capped, added, removed, filament, pool in _FILAMENT[start]:
            when = time * T
            label = f"{start}, read at {time}"
            rows += [
                Row(f"{label}: capped", capped, result.value(cells.skeleton.capped, when)),
                Row(f"{label}: added", added, result.value(cells.exchange.add.total, when), "U"),
                Row(f"{label}: removed", removed, result.value(cells.exchange.remove.total, when), "U"),
                Row(f"{label}: filament", filament, result.value(cells.actin_in_F, when), "U"),
                Row(f"{label}: local pool", pool, result.value(cells.actin_in_L, when), "U"),
            ]
    rows.sort(key=lambda r: (r.what.split("read at ")[1][0], r.what[0] != "S"))
    yield Table(
        1,
        "01-filament.md",
        "Two cells with the same inventory at time 1",
        "`cells.cell_1` and `cells.cell_2`, continuous response, from 0 to 3 T.",
        tuple(rows),
    )
    first = cells.cell_1.execute()
    yield Table(
        1,
        "01-filament.md",
        "A report at 1½",
        "The same two runs, asked at a time neither author scheduled. No rate was refreshed by asking.",
        (
            Row("Separate: filament at 1½", "5½", first.value(cells.actin_in_F, 1.5 * T), "U"),
            Row("Associated: filament at 1½", "5", cells.cell_2.execute().value(cells.actin_in_F, 1.5 * T), "U"),
        ),
        printed=False,
    )


_FILAMENT = {
    "Separate": [(1, "No", "2", "1", "5", "3"), (3, "Yes", "4", "2", "6", "2")],
    "Associated": [(1, "Yes", "2", "1", "5", "3"), (3, "Yes", "2", "1", "5", "3")],
}


def _chapter_7() -> Iterator[Table]:
    rows: list[Row] = []
    choices = [
        ("No control", rna.no_control, "2", "1.25", "5.75"),
        ("Scale production", rna.scale_production, "0.5", "1.25", "4.25"),
        ("Scale removal", rna.scale_removal, "2", "0.3125", "6.6875"),
    ]
    for label, run, made, removed, final in choices:
        result = run.sensed(every=1 * s).execute()
        moved = result.transfers(rna.R, since=1 * s, until=2 * s)
        lost = moved["turnover.remove"]
        assert isinstance(lost, Known) and isinstance(lost.value, Quantity)
        rows += [
            Row(f"{label}: made from 1 to 2 s", made, moved["turnover.make"], "amol"),
            Row(f"{label}: removed from 1 to 2 s", removed, Known(-lost.value), "amol"),
            Row(f"{label}: final R", final, result.value(rna.R), "amol"),
        ]
    yield Table(
        7,
        "07-functions.md",
        "One control, two possible targets",
        "`rna.no_control`, `scale_production` and `scale_removal`, with every rate sensed once per second and held.",
        tuple(rows),
    )


def _chapter_9() -> Iterator[Table]:
    yield Table(
        9,
        "09-histories.md",
        "Captured probability at time 1",
        "`rates.one_receptor` and `rates.two_receptors`. The laws read amounts that move, so they are integrated numerically.",
        (
            Row("One receptor: captured at 1", "0.264", capture.one_receptor.execute().value(capture.z)),
            Row("Two receptors: captured at 1", "0.400", capture.two_receptors.execute().value(capture.z)),
        ),
    )


def _chapter_10() -> Iterator[Table]:
    rows: list[Row] = []
    policies = [
        ("Four, proportional", sharing.four_proportional, ("4/3", "2/3"), "2", ("8/3", "4/3"), "2"),
        ("Two, proportional", sharing.two_proportional, ("4/3", "2/3"), "0", ("4/3", "2/3"), "1"),
        ("Four, first claimant has priority", sharing.four_priority, ("2", "0"), "2", ("4", "0"), "2"),
    ]
    for label, run, at_one, stock, at_three, empty in policies:
        result = run.execute()
        rows += [
            Row(f"{label}: first work at 1", at_one[0], result.value(sharing.work_1, 1 * T), "U"),
            Row(f"{label}: second work at 1", at_one[1], result.value(sharing.work_2, 1 * T), "U"),
            Row(f"{label}: stock at 1", stock, result.value(sharing.supply, 1 * T), "U"),
            Row(f"{label}: first work at 3", at_three[0], result.value(sharing.work_1, 3 * T), "U"),
            Row(f"{label}: second work at 3", at_three[1], result.value(sharing.work_2, 3 * T), "U"),
            Row(f"{label}: first empty", empty, result.first_time(sharing.supply <= 0 * U), "T"),
        ]
    yield Table(
        10,
        "10-sharing.md",
        "Two claimants on one stock",
        "`run.four_proportional`, `two_proportional` and `four_priority`, continuous response, from 0 to 3 T.",
        tuple(rows),
    )


def _chapter_13() -> Iterator[Table]:
    result = physics.two_seconds.sensed(every=1 * s).execute()
    rows: list[Row] = []
    intervals = [("0–1 s", 0, 1, "4", "2", "4", "20", "68", "2"), ("1–2 s", 1, 2, "3", "2", "1", "13", "74", "1")]
    for label, start, end, x, y, atp, sodium, potassium, charge in intervals:
        span = {"since": start * s, "until": end * s}
        rows += [
            Row(f"{label}: X", x, result.change(physics.pump.pump.extent, **span), "amol"),
            Row(f"{label}: Y", y, result.change(physics.sodium_return.back.extent, **span), "amol"),
            Row(f"{label}: ATP left", atp, result.value(physics.atp, end * s), "amol"),
            Row(f"{label}: Na⁺ inside", sodium, result.value(physics.na_in, end * s), "amol"),
            Row(f"{label}: K⁺ inside", potassium, result.value(physics.k_in, end * s), "amol"),
            Row(f"{label}: net charge amount out", charge, result.charge_crossed(physics.surface, **span), "amol"),
        ]
    yield Table(
        13,
        "13-physics.md",
        "One cycle, three readers",
        "`run.two_seconds`, with every rate sensed once per second and held.",
        tuple(rows),
    )
    stopped = physics.no_capacity.sensed(every=1 * s).execute()
    yield Table(
        13,
        "13-physics.md",
        "The same chapter in prose",
        "The same run, and `run.no_capacity` for the last two rows.",
        (
            Row("ADP gained over both intervals", "seven", result.value(physics.adp), "amol"),
            Row("Phosphate gained over both intervals", "seven", result.value(physics.phosphate), "amol"),
            Row("Proton product gained over both intervals", "seven", result.value(physics.proton), "amol"),
            Row("Water at 2 s", "93", result.value(physics.water), "amol"),
            Row("Capacity zero: ATP at 1 s", "eight", stopped.value(physics.atp, 1 * s), "amol"),
            Row("Capacity zero: sodium inside at 1 s", "32", stopped.value(physics.na_in, 1 * s), "amol"),
        ),
    )


def _chapter_14() -> Iterator[Table]:
    transport = motion.transport
    light, heavy = motion.light_load.execute(), motion.heavy_load.execute()
    yield Table(
        14,
        "14-motion.md",
        "Change only the load",
        "`run.light_load` and `run.heavy_load`. The speed is recovered from the force balance, and the arrival is located on the law.",
        (
            Row("Load 1: speed", "2", light.value(transport.velocity, 1 * T), "L/T"),
            Row("Load 1: the receiver acquires the object at", "2", light.occurrences(transport.arrival), "T"),
            Row("Load 3: speed", "1", heavy.value(transport.velocity, 1 * T), "L/T"),
            Row("Load 3: transfer occurs at", "4", heavy.occurrences(transport.arrival), "T"),
            Row("Load 1: holder at 3", "receiver", light.value(transport.holder, 3 * T)),
            Row("Load 3: holder at 3", "nothing", heavy.value(transport.holder, 3 * T)),
        ),
        printed=False,
    )
    pursuit = moving_receiver.pursuit
    met, apart = moving_receiver.light_load.execute(), moving_receiver.heavy_load.execute()
    separation = apart.value(pursuit.receiver_position, 5 * T), apart.value(pursuit.position, 5 * T)
    assert isinstance(separation[0], Known) and isinstance(separation[1], Known)
    assert isinstance(separation[0].value, Quantity) and isinstance(separation[1].value, Quantity)
    yield Table(
        14,
        "14-motion.md",
        "If the receiver also moves",
        "The edition gives this variation in prose only. `runs/moving_receiver.py` writes it as a component: "
        "the receiver starts at 4 L and moves away at 1 L/T.",
        (
            Row("Load 1: meets the cargo at", "4", met.occurrences(pursuit.contact), "T"),
            Row("Load 3: contact", "never", apart.occurrences(pursuit.contact)),
            Row("Load 3: separation at 5", "4", Known(separation[0].value - separation[1].value), "L"),
        ),
        printed=False,
    )


def _chapter_17() -> Iterator[Table]:
    first, edited = marker.first_start.execute(), marker.edited_start.execute()
    F = cells.actin_in_F
    rows: list[Row] = []
    for time, one, two in [("0", "4", "4"), ("1", "5", "5"), ("1½", "5½", "5"), ("2", "6", "5"), ("3", "6", "5")]:
        when = Quantity(Fraction(str(paper_value(time))), T)
        rows += [
            Row(f"First start: F at {time}", one, first.value(F, when), "U"),
            Row(f"Edited start: F at {time}", two, edited.value(F, when), "U"),
        ]
    rows += [
        Row("First start: marker attaches at", "1½", first.occurrences(marker.marker.attach), "T"),
        Row("First start: cap closes at", "2", first.occurrences(cells.skeleton.cap), "T"),
        Row("First start: holder at 3", "E", first.value(marker.marker.holder, 3 * T)),
        Row("Edited start: end becomes capped at", "1", edited.occurrences(cells.skeleton.cap), "T"),
        Row("Edited start: attachments", "never", edited.occurrences(marker.marker.attach)),
        Row("Edited start: holder at 3", "nothing", edited.value(marker.marker.holder, 3 * T)),
    ]
    yield Table(
        17,
        "17-composition.md",
        "A third contributor joins",
        "`run.first_start` and `run.edited_start`, continuous response, from 0 to 3 T.",
        tuple(rows),
        printed=False,
    )


CALCIUM = [
    ("1", "1", "1", "1", "8", "2"),
    ("1", "3", "3", "3", "8", "2"),
    ("2", "1", "2", "1.213", "7.213", "2.787"),
    ("2", "3", "6", "4.446", "6.446", "3.554"),
]


def _chapter_18() -> Iterator[Table]:
    as_transfers = {"1": calcium.unphosphorylated.execute(), "2": calcium.edited.execute()}
    as_relations = {"1": calcium.rate_one.execute(), "2": calcium.rate_two.execute()}
    for title, results, keys, how in [
        (
            "One calcium balance, written as two transfers",
            as_transfers,
            ("pump.pump.total", "return.back.total", "C.calcium", "S.calcium"),
            "`run.unphosphorylated` and `run.edited`.",
        ),
        (
            "The same balance, written as relations",
            as_relations,
            ("P", "R", "C", "S"),
            "`run.rate_one` and `run.rate_two`.",
        ),
    ]:
        rows: list[Row] = []
        for rate, time, *values in CALCIUM:
            when = Quantity(Fraction(time), T)
            for name, key, paper in zip(("pumped P", "returned R", "cytoplasm C", "reticulum S"), keys, values):
                rows.append(Row(f"Pump rate {rate}, time {time}: {name}", paper, results[rate].value(key, when), "U"))
        yield Table(18, "time.md", title, how, tuple(rows))


def _chapter_19() -> Iterator[Table]:
    pump = relations.pump
    continuous = relations.two_seconds.execute()
    yield Table(
        19,
        "18-foundations.md",
        "The pump responding continuously",
        "`pump.two_seconds`, five laws over one interval, integrated numerically to a relative tolerance of 1e-9.",
        (
            Row("ATP at 2 s", "1.85222", continuous.value(pump.A), "amol"),
            Row("Sodium inside at 2 s", "15.55667", continuous.value(pump.N), "amol"),
            Row("Sodium inside at 2 s, as the chapter opens", "15.557", continuous.value(pump.N), "amol"),
        ),
    )
    rows: list[Row] = []
    steps = [("1", "13.000"), ("½", "14.393"), ("¼", "15.002"), ("⅛", "15.286"), ("1/256", "15.548")]
    for step, fresh in steps:
        size = Quantity(Fraction(str(paper_value(step))), s)
        every_step = relations.two_seconds.solved_by(left_edge(size)).execute()
        sensed = relations.two_seconds.sensed(every=1 * s).solved_by(left_edge(size)).execute()
        rows += [
            Row(f"Step {step} s: fresh every step, Na inside at 2", fresh, every_step.value(pump.N), "amol"),
            Row(f"Step {step} s: sensed once per second", "13.000", sensed.value(pump.N), "amol"),
        ]
    yield Table(
        19,
        "18-foundations.md",
        "A step is a method. A sensing interval is biology.",
        "`pump.two_seconds` with `solved_by(left_edge(step))`, and again with `sensed(every=1 * s)` as well.",
        tuple(rows),
    )


def tables() -> tuple[Table, ...]:
    """Every table, computed now."""
    chapters = (_chapter_1, _chapter_7, _chapter_9, _chapter_10, _chapter_13, _chapter_14, _chapter_17)
    return tuple(t for chapter in (*chapters, _chapter_18, _chapter_19) for t in chapter())


def open_runs() -> tuple[Open, ...]:
    """Runs whose answer the edition says is open. The engine must say so too, and say where."""
    emptying = calcium.edited.changing({calcium.C: 1 * U}, label="cytoplasm starts at 1 U")
    third = replace(physics.two_seconds, until=3 * s).sensed(every=1 * s)
    return (
        Open("ch07 `run.two_controls`", "Two unrelated controls replace one rate.", rna.two_controls.execute()),
        Open("ch10 `run.no_policy`", "Two claimants and no sharing policy.", sharing.no_policy.execute()),
        Open("ch17 `run.tie`", "The threshold is 6 U, so the marker and the cap come due together.", marker.tie.execute()),
        Open("ch17 `run.both_kept`", "The same tie, with both orders kept on purpose.", marker.both_kept.execute()),
        Open(
            "ch17 `run.final_amount_only`",
            "The exchange is replaced by its final amount.",
            marker.final_amount_only.execute(),
        ),
        Open(
            "ch18 `run.edited`, C starts at 1 U",
            "The cytoplasm empties. The chapter says a check at contact does not guarantee a unique continuation.",
            emptying.execute(),
        ),
        Open(
            "ch13 `run.two_seconds`, run to 3 s",
            "Held for a third second, the rate would take ATP below zero. No rate states a rule for that.",
            third.execute(),
        ),
    )


def render() -> str:
    found = tables()
    total = sum(len(t.rows) for t in found)
    agreeing = sum(r.agrees for t in found for r in t.rows)
    lines = [
        "# What the engine computes",
        "",
        "Written by `uv run python -m runs.tables`. A test fails when this page is out of date.",
        "",
        "The third edition worked every table with a time column on paper. Its package checks a "
        "description and does not advance time. This page executes the edition's own example files on "
        "the engine in this repository and puts each computed value beside the paper value. "
        f"**{agreeing} of {total} values agree.**",
        "",
        "A value marked *about* was integrated numerically or located by a numerical search. Every other "
        "computed value is an exact fraction. A paper value is written as the edition prints it.",
        "",
    ]
    chapter = 0
    for table in found:
        if table.chapter != chapter:
            chapter = table.chapter
            lines += [f"## Chapter {chapter}", ""]
        lines += [
            f"### {table.title}",
            "",
            f"[The chapter]({runs.EDITION.relative_to(runs.ROOT).as_posix()}/{table.page}). {table.how}",
            "",
            "| Value | Paper | Computed | |",
            "| --- | ---: | ---: | --- |",
        ]
        for row in table.rows:
            unit = f" {row.unit}" if row.unit else ""
            verdict = "agrees" if row.agrees else "**differs**"
            lines.append(f"| {row.what} | {row.paper} | {row.computed}{unit} | {verdict} |")
        lines.append("")
    lines += [
        "## Runs the edition leaves open",
        "",
        "For these runs the edition says a decision or a value is missing. The engine has to stop where "
        "the edition stops. It reports the first instant affected and keeps every answer that does not "
        "depend on the missing piece.",
        "",
        "| Run | What is missing | Status | Finding | At | Kept |",
        "| --- | --- | --- | --- | ---: | --- |",
    ]
    for item in open_runs():
        lines.append(
            f"| {item.run} | {item.edition} | {item.result.status} | {item.finding} | {item.when} | {item.kept} |"
        )
    lines += [
        "",
        "## One of those findings in full",
        "",
        "`uv run python -m runs examples.ch17_marker.run tie` prints this.",
        "",
        "```text",
        marker.tie.execute().render(),
        "```",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str]) -> int:
    text = render()
    differing = [r for t in tables() for r in t.rows if not r.agrees]
    for row in differing:
        print(f"differs: {row.what}: paper {row.paper}, computed {row.computed}")
    if "--check" in argv:
        current = RESULTS.read_text() if RESULTS.exists() else ""
        if current != text:
            print("RESULTS.md is out of date. Run: uv run python -m runs.tables")
            return 1
        return 1 if differing else 0
    RESULTS.write_text(text)
    print(f"wrote {RESULTS.name}")
    return 1 if differing else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

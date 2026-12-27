"""What a run found, and how to ask it questions.

A result keeps every stretch between two changes, so a question about any time
in the run can be answered afterwards without a new chance to act. Each answer
is one of the kinds in :mod:`cellmodel.answers`. An exact value is ``Known``.
A value that needed numerical integration is ``Approximate`` and says how. A
value that depended on a decision nobody supplied is ``Unknown`` and says
which. Where two orders of events were both admissible the result holds both
histories, and a question they answer differently gets ``Alternatives``.
"""

from __future__ import annotations

import json
from typing import Any
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from fractions import Fraction

from cellmodel import linear, numeric
from cellmodel.answers import (
    Alternatives,
    Answer,
    Approximate,
    Inapplicable,
    Known,
    Unknown,
)
from cellmodel.description import ConditionInfo, Nothing, StartValue, Value, nothing
from cellmodel.engine import (
    SEARCH_POINTS,
    SEARCH_TEXT,
    Branch,
    Engine,
    Lost,
    Occurrence,
    Segment,
    Values,
    Wait,
    _shifted,
)
from cellmodel.expr import Condition, Direct
from cellmodel.model import (
    Diagnostic,
    ExecutionRefused,
    Expectation,
    KeyLike,
    Run,
    Severity,
    _show,
    key_of,
)
from cellmodel.units import Quantity, Unit, plain

__all__ = ["Compared", "History", "Reported", "Result", "Saved", "execute"]

Reading = bool | str | Nothing | Quantity | tuple[Quantity, ...]
"""What a question about one time can return: a fact's value, or the times an event acted."""


@dataclass(frozen=True)
class Saved:
    """A result at one instant, with everything needed to continue it.

    It holds the persistent values, the carried parameters, each pending wait
    and its progress, which opportunities are spent, any rates being held and
    so the phase of sensing, what was lost and why, the choices already made
    and the occurrences so far. It is taken after everything due at its
    instant has settled, so resuming replays none of it.

    A result that keeps several histories is saved with all of them. The
    fields describe the first, and ``others`` holds the rest.
    """

    label: str
    time: Quantity
    values: Mapping[str, StartValue]
    parameters: Mapping[str, Quantity]
    waits: Mapping[str, tuple[Quantity, bool]]
    spent: frozenset[str]
    armed: Mapping[str, bool]
    retired: frozenset[str]
    held: Mapping[str, Quantity | None] | None
    occurrences: tuple[Occurrence, ...]
    lost: Mapping[str, Lost]
    gaps: Mapping[str, tuple[tuple[Fraction, Fraction, Lost], ...]]
    approx: Mapping[str, Fraction]
    blocked: Mapping[str, Lost]
    choices: tuple[str, ...]
    findings: tuple[Diagnostic, ...] = ()
    methods: frozenset[str] = frozenset()
    stopped: bool = False
    tainted: frozenset[str] = frozenset()
    late: frozenset[str] = frozenset()
    time_exact: bool = True
    coarse: bool = False
    inexact_waits: frozenset[str] = frozenset()
    scale: Mapping[str, float] = field(default_factory=dict)
    stalls: int = 0
    recent: tuple[Fraction, ...] = ()
    streak: Fraction = Fraction(0)
    cleared: Mapping[str, tuple[tuple[Fraction, Fraction], ...]] = field(default_factory=dict)
    others: tuple[Saved, ...] = ()

    def each(self) -> tuple[Saved, ...]:
        """Every history saved here, one at a time."""
        return (replace(self, others=()), *self.others)

    def branch(self) -> Branch:
        return Branch(
            time=self.time.value,
            values=dict(self.values),
            waits={
                k: Wait(q.value, counting, k not in self.inexact_waits)
                for k, (q, counting) in self.waits.items()
            },
            findings=list(self.findings),
            stopped=self.stopped,
            tainted=set(self.tainted),
            late=set(self.late),
            late_at=self.time.value,
            now_exact=self.time_exact,
            coarse=self.coarse,
            scale=dict(self.scale),
            stalls=self.stalls,
            recent=self.recent,
            streak=self.streak,
            resumed=True,
            lost=dict(self.lost),
            gaps={k: list(v) for k, v in self.gaps.items()},
            approx=dict(self.approx),
            cleared={k: list(v) for k, v in self.cleared.items()},
            spent=set(self.spent),
            armed=dict(self.armed),
            retired=set(self.retired),
            blocked=dict(self.blocked),
            held=None if self.held is None else dict(self.held),
            log=list(self.occurrences),
            choices=self.choices,
            opening=dict(self.values),
        )

    def to_json(self) -> str:
        """The saved state as text. :meth:`from_json` reads it back exactly."""
        return json.dumps(self._plain(), indent=2, sort_keys=True)

    def _plain(self) -> dict[str, object]:
        plain_lost = {k: _lost_out(v) for k, v in self.lost.items()}
        return dict(
            {
                "label": self.label,
                "time": _out(self.time),
                "values": {k: _out(v) for k, v in self.values.items()},
                "parameters": {k: _out(v) for k, v in self.parameters.items()},
                "waits": {k: [_out(q), counting] for k, (q, counting) in self.waits.items()},
                "spent": sorted(self.spent),
                "armed": dict(self.armed),
                "retired": sorted(self.retired),
                "held": None
                if self.held is None
                else {k: None if v is None else _out(v) for k, v in self.held.items()},
                "occurrences": [
                    [str(o.time), o.event, [[f, _out(v)] for f, v in o.sets], o.exact, o.cancelled]
                    for o in self.occurrences
                ],
                "lost": plain_lost,
                "gaps": {
                    k: [[str(a), str(b), _lost_out(why)] for a, b, why in v]
                    for k, v in self.gaps.items()
                },
                "approx": {k: str(v) for k, v in self.approx.items()},
                "cleared": {k: [[str(a), str(b)] for a, b in v] for k, v in self.cleared.items()},
                "blocked": {k: _lost_out(v) for k, v in self.blocked.items()},
                "choices": list(self.choices),
                "methods": sorted(self.methods),
                "findings": [_finding_out(f) for f in self.findings],
                "stopped": self.stopped,
                "tainted": sorted(self.tainted),
                "late": sorted(self.late),
                "time_exact": self.time_exact,
                "coarse": self.coarse,
                "inexact_waits": sorted(self.inexact_waits),
                "scale": {k: v.hex() for k, v in sorted(self.scale.items())},
                "stalls": self.stalls,
                "recent": [str(gap) for gap in self.recent],
                "streak": str(self.streak),
                "others": [other._plain() for other in self.others],
            }
        )

    @staticmethod
    def from_json(text: str) -> Saved:
        return Saved._read(json.loads(text))

    @staticmethod
    def _read(raw: Any) -> Saved:
        time = _in(raw["time"])
        assert isinstance(time, Quantity)
        return Saved(
            label=raw["label"],
            time=time,
            values={k: _in(v) for k, v in raw["values"].items()},
            parameters={k: _quantity(v) for k, v in raw["parameters"].items()},
            waits={k: (_quantity(q), bool(c)) for k, (q, c) in raw["waits"].items()},
            spent=frozenset(raw["spent"]),
            armed={k: bool(v) for k, v in raw["armed"].items()},
            retired=frozenset(raw["retired"]),
            held=None
            if raw["held"] is None
            else {k: None if v is None else _quantity(v) for k, v in raw["held"].items()},
            occurrences=tuple(
                Occurrence(
                    Fraction(t), event, tuple((f, _discrete(v)) for f, v in sets), exact, cancelled
                )
                for t, event, sets, exact, cancelled in raw["occurrences"]
            ),
            lost={k: _lost_in(v) for k, v in raw["lost"].items()},
            gaps={
                k: tuple((Fraction(a), Fraction(b), _lost_in(why)) for a, b, why in v)
                for k, v in raw["gaps"].items()
            },
            approx={k: Fraction(v) for k, v in raw["approx"].items()},
            cleared={
                k: tuple((Fraction(a), Fraction(b)) for a, b in v) for k, v in raw["cleared"].items()
            },
            blocked={k: _lost_in(v) for k, v in raw["blocked"].items()},
            choices=tuple(raw["choices"]),
            methods=frozenset(raw["methods"]),
            findings=tuple(_finding_in(f) for f in raw["findings"]),
            stopped=bool(raw["stopped"]),
            tainted=frozenset(raw["tainted"]),
            late=frozenset(raw["late"]),
            time_exact=bool(raw["time_exact"]),
            coarse=bool(raw["coarse"]),
            inexact_waits=frozenset(raw["inexact_waits"]),
            scale={k: float.fromhex(v) for k, v in raw["scale"].items()},
            stalls=int(raw["stalls"]),
            recent=tuple(Fraction(gap) for gap in raw["recent"]),
            streak=Fraction(raw["streak"]),
            others=tuple(Saved._read(other) for other in raw["others"]),
        )


def _out(value: StartValue) -> object:
    if isinstance(value, Quantity):
        return {"value": str(value.value), "unit": [list(d) for d in value.unit.dims]}
    if isinstance(value, Nothing):
        return {"nothing": True}
    if isinstance(value, (bool, str)):
        return value
    raise TypeError(f"An unknown value is not saved as a value: {value}")


def _in(raw: object) -> StartValue:
    if isinstance(raw, dict):
        if raw.get("nothing"):
            return nothing
        dims = tuple((str(symbol), int(power)) for symbol, power in raw["unit"])
        return Quantity(Fraction(raw["value"]), Unit(dims))
    assert isinstance(raw, (bool, str))
    return raw


def _quantity(raw: object) -> Quantity:
    found = _in(raw)
    assert isinstance(found, Quantity)
    return found


def _discrete(raw: object) -> bool | str | Nothing:
    found = _in(raw)
    assert not isinstance(found, (Quantity, Unknown))
    return found


def _finding_out(finding: Diagnostic) -> dict[str, object]:
    return {
        "code": finding.code,
        "severity": finding.severity.value,
        "where": list(finding.where),
        "question": finding.question,
        "because": finding.because,
        "needed": finding.needed,
        "still_known": list(finding.still_known),
        "at": None if finding.at is None else _out(finding.at),
    }


def _finding_in(raw: dict[str, Any]) -> Diagnostic:
    return Diagnostic(
        raw["code"],
        Severity(raw["severity"]),
        tuple(raw["where"]),
        raw["question"],
        raw["because"],
        raw["needed"],
        tuple(raw["still_known"]),
        None if raw["at"] is None else _quantity(raw["at"]),
    )


def _lost_out(lost: Lost) -> list[str]:
    return [str(lost.since), lost.reason, lost.needs]


def _lost_in(raw: list[str]) -> Lost:
    return Lost(Fraction(raw[0]), raw[1], raw[2])


class History:
    """One history of a run: every stretch, every occurrence and what was lost."""

    def __init__(self, engine: Engine, branch: Branch, start: Fraction, until: Fraction) -> None:
        self.engine = engine
        self.branch = branch
        self.start = start
        self.until = until
        self.choices = branch.choices

    @property
    def label(self) -> str:
        return "; ".join(self.choices) or "the only history"

    @property
    def occurrences(self) -> tuple[Occurrence, ...]:
        return tuple(self.branch.log)

    # ----- finding the state at one time -------------------------------------

    def _segment(self, time: Fraction, before: bool) -> Segment | None:
        segments = self.branch.segments
        if not segments or time < self.start or time > self.until:
            return None
        if before:
            for segment in segments:
                if segment.t0 < time <= segment.t1:
                    return segment
            return None
        for segment in reversed(segments):
            if segment.t0 <= time <= segment.t1:
                return segment
        return segments[-1] if time > segments[-1].t1 else None

    def _values(self, segment: Segment, time: Fraction) -> Values:
        time = min(time, segment.t1)
        values = _shifted(segment.start, segment.slope, time - segment.t0)
        if not segment.numeric or time == segment.t0:
            return values
        keys = segment.numeric
        at, known = next(step for step in reversed(segment.steps) if step[0] <= time)
        numbers = [float(known[k]) for k in keys]
        if at != time:
            slope, _ = self.engine.slope_function(
                segment.start, segment.slope, segment.mode, keys, segment.rates
            )
            numbers, _ = numeric.step(slope, float(at - segment.t0), numbers, float(time - at))
        for key, number in zip(keys, numbers):
            old = segment.start[key]
            assert isinstance(old, Quantity)
            values[key] = Quantity(Fraction(number), old.unit)
        return values

    def state(self, time: Fraction, before: bool = False) -> tuple[Values, Segment] | None:
        """Every carried value at one time, and the stretch it lies in."""
        if before and time == self.start:
            first = self.branch.segments[0] if self.branch.segments else None
            if first is None or self.branch.resumed:
                return None  # a resumed result begins with the checkpoint already settled
            return dict(self.branch.opening), first
        segment = self._segment(time, before)
        return None if segment is None else (self._values(segment, time), segment)

    def _approximate(
        self, keys: set[str] | frozenset[str], time: Fraction, before: bool = False
    ) -> bool:
        """Whether any of these values is approximate at a time, or just before it."""
        approx, cleared = self.branch.approx, self.branch.cleared
        for key in keys:
            if key in approx and approx[key] < time:
                return True
            for since, until in cleared.get(key, ()):
                # An exact write at ``until`` made the fact exact from that instant on.
                if since < time and (time < until or (before and time == until)):
                    return True
        return False

    def _exact_time(self, time: Fraction) -> bool:
        """Whether a time counted from the opening of its stretch is exact."""
        for segment in self.branch.segments:
            if segment.t0 <= time < segment.t1 or segment.t0 == time == segment.t1:
                return segment.exact_start
        return self.branch.now_exact

    def _why_lost(self, key: str, time: Fraction) -> Unknown:
        lost = self.branch.lost.get(key)
        if lost is None or lost.since > time:
            for since, until, why in self.branch.gaps.get(key, []):
                if since <= time <= until:
                    lost = why
        if lost is None:
            return Unknown(f"{key} is not known at {self.engine.quantity(time)}.")
        return Unknown(lost.reason, lost.needs)

    # ----- answering ---------------------------------------------------------

    def answer(self, key: str, time: Fraction, before: bool = False) -> Answer[Reading]:
        engine = self.engine
        declared = (
            key in engine.facts
            or key in engine.record_units
            or key in engine.derives
            or (key.endswith(".history") and key[: -len(".history")] in engine.model.events())
        )
        if not declared:
            return Inapplicable(f"No contribution declares {key}.")
        if key in engine.supplied:
            for supply in engine.model.supplies():
                if supply.fact == key and supply.at == engine.quantity(time):
                    return Known(supply.value)
        found = self.state(time, before)
        if found is None:
            if before and time == self.start and self.branch.resumed:
                return Inapplicable(
                    f"This result resumes from {engine.quantity(time)} with that instant already "
                    "settled. The state before it belongs to the result that was saved."
                )
            return Inapplicable(
                f"{engine.quantity(time)} is outside the run, which covers "
                f"{engine.quantity(self.start)} to {engine.quantity(self.until)}."
            )
        values, segment = found
        how = engine.method_text()
        if key.endswith(".history") and key not in engine.facts:
            if key in self.branch.lost and self.branch.lost[key].since <= time:
                return self._why_lost(key, time)
            event = key[: -len(".history")]
            when = [
                o
                for o in self.branch.log
                if o.event == event and not o.cancelled and (o.time < time or (o.time == time and not before))
            ]
            times = tuple(engine.quantity(o.time) for o in when)
            searched = self._approximate({key}, time)
            return Approximate(times, how) if searched or not all(o.exact for o in when) else Known(times)
        if key in engine.derives:
            derive = engine.derives[key]
            assert derive.value is not None
            snapshot = engine.snapshot(values, segment.mode)
            value = derive.value(snapshot)
            if value is None:
                missing = sorted(r for r in derive.reads if r not in snapshot)
                return Unknown(
                    f"{key} reads {', '.join(missing) or 'a value'} that is not known at "
                    f"{engine.quantity(time)}.",
                    self._why_lost(missing[0], time).reason if missing else "",
                )
            reads = self._through_balances(set(derive.reads), segment)
            return Approximate(value, how) if self._approximate(reads, time, before) else Known(value)
        if key in engine.recovered:
            snapshot = engine.snapshot(values, segment.mode)
            recovered = snapshot.get(key)
            if isinstance(recovered, Quantity):
                reads = self._through_balances({key}, segment)
                if self._approximate(reads, time, before):
                    return Approximate(recovered, how)
                return Known(recovered)
            return self._unrecovered(key, values, segment, time)
        if key not in values:
            return self._why_lost(key, time)
        carried = values[key]
        assert not isinstance(carried, Unknown)
        if self._approximate({key}, time, before):
            return Approximate(carried, how)
        return Known(carried)

    def _through_balances(self, reads: set[str], segment: Segment) -> set[str]:
        if reads.intersection(self.engine.recovered):
            reads = reads | self.engine.aim_reads
            for key in segment.mode.balances:
                reads = reads | set(self.engine.balances[key].reads)
        return reads

    def _unrecovered(
        self, key: str, values: Values, segment: Segment, time: Fraction
    ) -> Answer[Reading]:
        """Say why the balances in force do not give one value for an unknown."""
        engine = self.engine
        base: Values = {**engine.constants, **engine.parameters, **values}
        fact = engine.facts[key]
        assert fact.unit is not None

        def probing(name: str) -> linear.Probe:
            evaluate = engine.balances[name].value
            assert evaluate is not None
            return lambda unknowns: evaluate({**base, **unknowns})

        def asked(unknowns: Mapping[str, Quantity]) -> Quantity | None:
            return unknowns.get(key)

        if key not in {f.key for f in engine.free}:
            return Unknown(f"No balance mentions {key} and it has no starting value.", "A relation.")
        # What the balances read may itself have been lost. Then that is the reason.
        available = base.keys() | {f.key for f in engine.free}
        reading = {r for name in segment.mode.balances for r in engine.balances[name].reads}
        for read in sorted(reading | engine.aim_reads):
            if read not in available:
                return self._why_lost(read, time)
        balances = {name: probing(name) for name in segment.mode.balances}

        def aiming(evaluate: Value) -> linear.Probe:
            return lambda unknowns: evaluate({**base, **unknowns})

        aims = [
            linear.Aim(aim.text, aiming(aim.value), aim.most)
            for aim in engine.aims
            if aim.value is not None
        ]
        answer = linear.solve(asked, fact.unit, balances, engine.free, aims)
        if isinstance(answer, Known):
            return Unknown(f"{key} reads a value that is not known.", "The missing value.")
        return answer

    def rate(self, key: str, time: Fraction) -> Answer[Quantity]:
        """The granted rate of a flow, cycle or law from this instant on."""
        engine = self.engine
        if key not in engine.effects:
            return Inapplicable(f"No contribution declares a flow, cycle or law named {key}.")
        found = self.state(time)
        if found is None:
            return Inapplicable(f"{engine.quantity(time)} is outside the run.")
        values, segment = found
        opening = not segment.numeric or time == segment.t0
        snapshot = engine.snapshot(values, segment.mode)
        rates = segment.rates if opening else engine.rates(snapshot, segment.mode)
        if key in segment.mode.retired:
            return Inapplicable(f"{key} has ended. Its stopping condition was met.")
        rate = None if key in segment.blocked else rates.get(key)
        if rate is None:
            blocked = self.branch.blocked.get(key)
            if blocked is not None:
                return Unknown(blocked.reason, blocked.needs)
            asked = [f for f in self.branch.findings if key in f.where]
            if asked:
                return Unknown(f"{asked[0].question} {asked[0].because}", asked[0].needed)
            return Unknown(f"The rate of {key} reads a value that is not known.")
        # A rate that is switched off reads no amount, and is exactly zero if what switched
        # it off is exact.
        inputs = self._through_balances(set(engine._decides(key, snapshot)), segment)
        approximate = (
            engine.numerical_grid  # a rate held over a numerical step stands in for a moving one
            or (segment.mode.held is not None and self.branch.coarse)
            or (not opening and bool(inputs & set(segment.numeric)))
            or (opening and key in segment.curved)
            or self._approximate(inputs, time)
        )
        return Approximate(rate, engine.method_text()) if approximate else Known(rate)

    def first_time(self, condition: ConditionInfo) -> Answer[Quantity | Nothing]:
        """The first instant in the run at which a condition holds.

        A strict comparison has no first instant. The answer is then the
        instant from which it holds. On a stretch of constant rates a condition
        made of straight-line comparisons is decided exactly. Any other is
        searched, and the answer is approximate.
        """
        engine = self.engine
        holds = condition.holds
        assert holds is not None
        searched = False
        sampled = False

        def how() -> str:
            """Every approximation behind this answer, the search made here included."""
            made = engine.method_text()
            if not sampled or SEARCH_TEXT in made:
                return made
            exact_run = not engine.used and not engine.numerical_grid
            return SEARCH_TEXT if exact_run else f"{made}, and {SEARCH_TEXT}"

        def judged(segment: Segment, time: Fraction) -> bool | None:
            return holds(engine.snapshot(self._values(segment, time), segment.mode))

        def timed(time: Fraction, segment: Segment, exact: bool) -> Answer[Quantity | Nothing]:
            at = engine.quantity(time)
            reads = self._through_balances(set(condition.reads), segment)
            sure = exact and not searched and self._exact_time(time) and not self._approximate(reads, time)
            return Known(at) if sure else Approximate(at, how())

        for segment in self.branch.segments:
            now = judged(segment, segment.t0)
            if now is None:
                return Unknown(
                    f"The condition reads a value that is not known from {engine.quantity(segment.t0)}."
                )
            if now:
                return timed(segment.t0, segment, True)
            span = segment.t1 - segment.t0
            if span == 0:
                continue
            straight = (
                not segment.numeric
                and all(m.affine for m in condition.margins)
                and engine._straight(condition.reads, segment.mode)
            )
            if straight:
                # Each comparison is a straight line here, so the truth of the condition can
                # change only where one of them crosses zero. Judge every piece between.
                eps = engine.epsilon(self.until)
                base = engine.snapshot(segment.start, segment.mode)
                near = engine.snapshot(_shifted(segment.start, segment.slope, eps), segment.mode)
                cuts: set[Fraction] = set()
                for margin in condition.margins:
                    assert margin.value is not None
                    g0, g1 = margin.value(base), margin.value(near)
                    if g0 is None or g1 is None or g1.value == g0.value:
                        continue
                    offset = -g0.value * eps / (g1.value - g0.value)
                    if 0 < offset < span:
                        cuts.add(offset)
                edges = [Fraction(0), *sorted(cuts), span]
                for low, high in zip(edges, edges[1:]):
                    if low and judged(segment, segment.t0 + low):
                        return timed(segment.t0 + low, segment, True)
                    if judged(segment, segment.t0 + (low + high) / 2):
                        return timed(segment.t0 + low, segment, True)
                continue
            # Integrated amounts, or a comparison that is not a straight line: search.
            searched = True
            if segment.numeric:
                # Eight points inside each step the integrator took, so that a condition
                # nothing was watching is looked at as closely as one that was.
                times = [segment.t0]
                for (a, _), (b, _) in zip(segment.steps, segment.steps[1:]):
                    times += [a + (b - a) * i / 8 for i in range(1, 9)]
            else:
                sampled = True
                times = [segment.t0 + span * i / SEARCH_POINTS for i in range(SEARCH_POINTS + 1)]
            times = self._with_turns(segment, sorted(set(times)), condition)
            earlier = segment.t0
            for later in times[1:]:
                if judged(segment, later):
                    low, high = earlier, later
                    for _ in range(50):
                        middle = Fraction((float(low) + float(high)) / 2)
                        if judged(segment, middle):
                            high = middle
                        else:
                            low = middle
                    return Approximate(engine.quantity(Fraction(float(high))), how())
                earlier = later
        if searched or self._approximate(set(condition.reads), self.until):
            return Approximate(nothing, how())
        return Known(nothing)

    def _with_turns(
        self, segment: Segment, times: list[Fraction], condition: ConditionInfo
    ) -> list[Fraction]:
        """The same points, and the point at which each comparison turns back between them.

        A comparison that passes its threshold and returns between two points
        is caught at its turning point.
        """
        engine = self.engine
        extra: list[Fraction] = []
        for margin in condition.margins:
            value = margin.value
            assert value is not None

            def at(time: Fraction, value: Value = value) -> float | None:
                found = value(engine.snapshot(self._values(segment, time), segment.mode))
                return None if found is None else float(found.value)

            seen = [at(time) for time in times]
            for i in range(1, len(times) - 1):
                a, b, c = seen[i - 1], seen[i], seen[i + 1]
                if a is None or b is None or c is None or b == 0:
                    continue
                side = 1 if b > 0 else -1
                if not (side * b <= side * a and side * b <= side * c):
                    continue
                low, high = float(times[i - 1]), float(times[i + 1])
                for _ in range(40):
                    one, two = low + (high - low) / 3, high - (high - low) / 3
                    p, q = at(Fraction(one)), at(Fraction(two))
                    if p is None or q is None:
                        break
                    if side * p <= side * q:
                        high = two
                    else:
                        low = one
                turn = Fraction((low + high) / 2)
                if times[i - 1] < turn < times[i + 1]:
                    extra.append(turn)
        return sorted({*times, *extra})

    # ----- differences over an interval ---------------------------------------------

    def change(self, key: str, since: Fraction, until: Fraction) -> Answer[Reading]:
        """How much an amount or a record changed over an interval, in this history."""
        return _difference(
            self.answer(key, until), self.answer(key, since), self.engine.method_text()
        )

    def _moved_by_transfers(self, key: str) -> bool:
        """Whether this is an amount that flows, cycles and laws move."""
        declared = self.engine.facts.get(key)
        return declared is not None and declared.unit is not None

    def transfers(self, key: str, since: Fraction, until: Fraction) -> dict[str, Answer[Reading]]:
        found: dict[str, Answer[Reading]] = {}
        if not self._moved_by_transfers(key):
            return found
        for source, changes in self.engine.effects.items():
            per = sum((p for target, p in changes if target == key), Fraction(0))
            if per == 0:
                continue
            moved = self.change(changes[-1][0], since, until)
            found[source] = _scaled(moved, per, self.engine.facts[key].unit)
        return found

    def unaccounted(self, key: str, since: Fraction, until: Fraction) -> Answer[Reading]:
        if not self._moved_by_transfers(key):
            return Inapplicable(
                f"{key} is not an amount that transfers move, so no transfer accounts for it."
            )
        left = self.change(key, since, until)
        for moved in self.transfers(key, since, until).values():
            left = _difference(left, moved, self.engine.method_text())
        return left

    def charge_crossed(self, boundary: str, since: Fraction, until: Fraction) -> Answer[Reading]:
        how = self.engine.method_text()
        total: Answer[Reading] | None = None
        if boundary not in self.engine.model.boundaries():
            return Inapplicable(f"No contribution declares a boundary named {boundary}.")
        for source, per in sorted(self.engine.model.crossing_charge(boundary).items()):
            record = self.engine.effects[source][-1][0]
            part = _scaled(self.change(record, since, until), per, None)
            total = part if total is None else _difference(total, _scaled(part, Fraction(-1), None), how)
        return total if total is not None else Inapplicable(f"Nothing crosses {boundary}.")

    def saved(self, run: Run) -> Saved:
        branch, engine = self.branch, self.engine
        return Saved(
            label=run.label,
            time=engine.quantity(branch.time),
            values=dict(branch.values),
            parameters={k: run.parameter(k) for k in run.model.parameters()},
            waits={
                k: (engine.quantity(w.progress), w.counting) for k, w in branch.waits.items()
            },
            spent=frozenset(branch.spent),
            armed=dict(branch.armed),
            retired=frozenset(branch.retired),
            held=None if branch.held is None else dict(branch.held),
            occurrences=tuple(branch.log),
            lost=dict(branch.lost),
            gaps={k: tuple(v) for k, v in branch.gaps.items()},
            approx=dict(branch.approx),
            cleared={k: tuple(v) for k, v in branch.cleared.items()},
            blocked=dict(branch.blocked),
            choices=branch.choices,
            methods=frozenset(self.engine.used),
            findings=tuple(branch.findings),
            stopped=branch.stopped,
            tainted=frozenset(branch.tainted),
            late=frozenset(branch.late) if branch.late_at == branch.time else frozenset(),
            time_exact=branch.now_exact,
            coarse=branch.coarse,
            inexact_waits=frozenset(k for k, w in branch.waits.items() if not w.exact),
            scale=dict(branch.scale),
            stalls=branch.stalls,
            recent=branch.recent,
            streak=branch.streak,
        )


@dataclass(frozen=True)
class Reported:
    """One requested observation and its answer."""

    what: str
    at: Quantity | None
    side: str
    answer: Answer[Reading]


@dataclass(frozen=True)
class Compared:
    """One paper answer beside what the engine computed."""

    expectation: Expectation
    answer: Answer[Reading]
    agrees: bool


class Result:
    """Everything a run established, and what it had to leave open."""

    def __init__(
        self, run: Run, engine: Engine, histories: list[History], start: Fraction, until: Fraction
    ) -> None:
        self.run = run
        self.engine = engine
        self.histories = tuple(histories)
        self.start = engine.quantity(start)
        self.until = engine.quantity(until)
        found: dict[tuple[str, tuple[str, ...], Quantity | None], Diagnostic] = {}
        for history in histories:
            for finding in history.branch.findings:
                # Two histories can meet the same question at different times.
                found.setdefault((finding.code, finding.where, finding.at), finding)
        self.findings: tuple[Diagnostic, ...] = tuple(
            sorted(found.values(), key=lambda d: (d.at.value if d.at else Fraction(0), d.code, d.where))
        )

    # ----- what kind of result this is -----------------------------------------

    @property
    def unique(self) -> bool:
        """Whether one history remains."""
        return len(self.histories) == 1

    @property
    def status(self) -> str:
        """``settled``, ``alternatives kept`` or ``open``.

        ``open`` means a decision or a value was missing. The findings say
        which, and every answer that does not depend on it is still given.
        """
        if self.findings:
            return "open"
        return "settled" if self.unique else "alternatives kept"

    def history(self) -> History:
        """The one history. Raises if several remain."""
        if not self.unique:
            raise LookupError(
                f"Run {self.run.label!r} kept {len(self.histories)} histories: "
                + "; ".join(h.label for h in self.histories)
            )
        return self.histories[0]

    # ----- questions -------------------------------------------------------------

    def _time(self, at: Quantity | None) -> Fraction:
        if at is None:
            return self.until.value
        if at.unit != self.until.unit:
            raise ValueError(f"The run is timed in {self.until.unit}. {at} is not.")
        return at.value

    def _merged[V](self, answers: list[tuple[str, V]], floor: float = 0.0) -> V | Alternatives[Reading]:
        """One answer if every history gives it, and the alternatives otherwise.

        Two histories split their numerical steps differently, so an amount
        neither of them touched differently can still differ in its last
        digits. Approximate answers within the run's tolerance of each other
        are one answer.
        """
        first = answers[0][1]
        if all(answer == first for _, answer in answers):
            return first
        tolerance = 10 * self.engine.relative
        if all(_agree(answer, first, tolerance, floor) for _, answer in answers):
            return next((a for _, a in answers if isinstance(a, Approximate)), first)
        open_orders = [f for f in self.findings if f.code == "unsettled-order"]
        because = (
            " ".join(f"{f.question} {f.because}" for f in open_orders)
            if open_orders
            else "The run keeps both orders on purpose."
        )
        return Alternatives(tuple(answers), because, kept_on_purpose=not open_orders)

    def value(
        self, what: KeyLike, at: Quantity | None = None, *, before: bool = False
    ) -> Answer[Reading]:
        """A fact, a record or a derived value at one time. With no time, at the end of the run."""
        key, time = key_of(what), self._time(at)
        return self._merged(
            [(h.label, h.answer(key, time, before)) for h in self.histories], self._floor(key)
        )

    def _floor(self, key: str | None) -> float:
        """How far apart two approximate answers about one thing may be and still be one answer."""
        tolerance = 10 * self.engine.relative
        if key is None or key.endswith(".history"):
            return tolerance * float(self.until.value - self.start.value)  # a time
        return tolerance * max((h.branch.scale.get(key, 0.0) for h in self.histories), default=0.0)

    def occurrences(self, event: KeyLike) -> Answer[Reading]:
        """Every time an event acted."""
        return self.value(f"{key_of(event)}.history")

    def rate(self, of: KeyLike, at: Quantity | None = None) -> Answer[Reading]:
        """The granted rate of a flow, cycle or law from one instant on."""
        key, time = key_of(of), self._time(at)
        return self._merged([(h.label, h.rate(key, time)) for h in self.histories])

    def first_time(self, condition: Condition) -> Answer[Reading]:
        """The first instant at which a condition holds, or ``nothing`` if it never does.

        The condition is read from the retained history. Asking gives nothing
        in the cell a new opportunity to act.
        """
        info = condition.lower(Direct())
        return self._merged([(h.label, h.first_time(info)) for h in self.histories], self._floor(None))

    def _span(self, since: Quantity | None, until: Quantity | None) -> tuple[Fraction, Fraction]:
        return (self.start.value if since is None else self._time(since)), self._time(until)

    def change(
        self, what: KeyLike, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> Answer[Reading]:
        """How much an amount or a record changed over an interval."""
        key, (a, b) = key_of(what), self._span(since, until)
        return self._merged([(h.label, h.change(key, a, b)) for h in self.histories], self._floor(key))

    def transfers(
        self, fact: KeyLike, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> dict[str, Answer[Reading]]:
        """Which transfers account for the change in one amount over an interval.

        Each flow, cycle and law that changes the amount is listed with its
        signed contribution. The amounts come from the same accepted work
        that changed the stock, so a report cannot drift from the balance.
        """
        key, (a, b) = key_of(fact), self._span(since, until)
        each = [(h.label, h.transfers(key, a, b)) for h in self.histories]
        return {
            source: self._merged([(label, found[source]) for label, found in each], self._floor(key))
            for source in each[0][1]
        }

    def unaccounted(
        self, fact: KeyLike, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> Answer[Reading]:
        """The change in an amount that no transfer accounts for. It should be zero."""
        key, (a, b) = key_of(fact), self._span(since, until)
        return self._merged(
            [(h.label, h.unaccounted(key, a, b)) for h in self.histories], self._floor(key)
        )

    def charge_crossed(
        self, boundary: str, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> Answer[Reading]:
        """Net positive charge carried outward across a boundary over an interval.

        It is the declared charge of each crossing multiplied by the work
        accepted. The unit is the unit of the amounts that crossed, counted
        in elementary charges.
        """
        a, b = self._span(since, until)
        return self._merged([(h.label, h.charge_crossed(boundary, a, b)) for h in self.histories])

    def observations(self) -> tuple[Reported, ...]:
        """Every observation the run asked for, answered."""
        out: list[Reported] = []
        for observation in self.run.observations:
            for what in observation.what:
                answer = self.value(what, observation.at, before=observation.side == "before")
                out.append(Reported(what, observation.at, observation.side, answer))
        return tuple(out)

    def final(self) -> tuple[Reported, ...]:
        """Every declared fact, derived value and record at the end of the run."""
        engine = self.engine
        keys = [*sorted(engine.facts), *sorted(engine.derives), *sorted(engine.record_units)]
        return tuple(Reported(key, self.until, "settled", self.value(key)) for key in dict.fromkeys(keys))

    def compare(self) -> tuple[Compared, ...]:
        """Each paper answer the run carries, beside what was computed."""
        out: list[Compared] = []
        for expected in self.run.expectations:
            answer = self.value(expected.what, expected.at)
            out.append(Compared(expected, answer, _agrees(answer, expected.value)))
        return tuple(out)

    def saved(self, history: int | None = None) -> Saved:
        """The state at the end of this run, ready for :meth:`Run.resume`.

        Every history that remains is saved, so a resumed run keeps them all.
        Name one to continue it alone.
        """
        if history is not None:
            if not 0 <= history < len(self.histories):
                raise ValueError(
                    f"This result keeps {len(self.histories)} "
                    f"{'history' if len(self.histories) == 1 else 'histories'}, numbered from 0. "
                    f"There is no history {history}."
                )
            return self.histories[history].saved(self.run)
        first, *rest = (kept.saved(self.run) for kept in self.histories)
        return replace(first, others=tuple(rest))

    # ----- a report a person can read ------------------------------------------------

    def render(self) -> str:
        lines = [f"run: {self.run.label}, from {self.start} to {self.until}", f"status: {self.status}"]
        lines.append(f"reading of time: {self.engine.reading_text()}")
        for history in self.histories:
            if not self.unique:
                lines += ["", f"history: {history.label}"]
            lines.append("occurrences")
            if not history.occurrences:
                lines.append("  none")
            for o in history.occurrences:
                when = shown(self.engine.quantity(o.time), exact=o.exact)
                did = "cancelled" if o.cancelled else ", ".join(f"{f} = {_show(v)}" for f, v in o.sets)
                lines.append(f"  {when:<10} {o.event}: {did}")
        reported = self.observations()
        if reported:
            lines += ["", "observations"]
            for r in reported:
                when = "whole run" if r.at is None else f"{'before ' if r.side == 'before' else 'at '}{r.at}"
                lines.append(f"  {when:<10} {r.what} = {shown(r.answer)}")
        lines += ["", f"at the end, {self.until}"]
        for r in self.final():
            lines.append(f"  {r.what} = {_brief(r.answer)}")
        compared = self.compare()
        if compared:
            lines += ["", "paper answers"]
            for c in compared:
                when = "" if c.expectation.at is None else f" at {c.expectation.at}"
                verdict = "agrees " if c.agrees else "DIFFERS"
                lines.append(
                    f"  {verdict}  {c.expectation.what}{when}: paper {shown(c.expectation.value)}, "
                    f"computed {shown(c.answer)}"
                )
        for finding in self.findings:
            lines += ["", finding.render()]
        return "\n".join(lines)


def _brief(answer: Answer[Reading]) -> str:
    """An answer on one line. An unknown gives its question. The finding below gives the rest."""
    if isinstance(answer, Unknown):
        first = answer.reason.split("? ")[0]
        return f"unknown. {first}{'?' if first != answer.reason else ''}"
    return shown(answer)


def shown(value: object, places: int = 6, *, exact: bool = True) -> str:
    """An answer or a value as a reader would write it."""
    if isinstance(value, Known):
        return shown(value.value, places)
    if isinstance(value, Approximate):
        return shown(value.value, places, exact=False)
    if isinstance(value, Quantity):
        return plain(value) if exact else f"about {plain(value, places)}"
    if isinstance(value, tuple):
        return "(" + ", ".join(shown(v, places, exact=exact) for v in value) + ")" if value else "never"
    if isinstance(value, Alternatives):
        return "one of: " + "; ".join(f"{shown(a, places)} if {label}" for label, a in value.outcomes)
    if isinstance(value, (bool, Nothing)):
        return _show(value)
    return str(value)


def _difference(later: Answer[Reading], earlier: Answer[Reading], how: str) -> Answer[Reading]:
    for answer in (later, earlier):
        if not isinstance(answer, (Known, Approximate)):
            return answer
    assert isinstance(later, (Known, Approximate)) and isinstance(earlier, (Known, Approximate))
    a, b = later.value, earlier.value
    if not isinstance(a, Quantity) or not isinstance(b, Quantity):
        return Inapplicable("Only an amount or a record has a change.")
    exact = isinstance(later, Known) and isinstance(earlier, Known)
    return Known(a - b) if exact else Approximate(a - b, how)


def _scaled(answer: Answer[Reading], by: Fraction, unit: Unit | None) -> Answer[Reading]:
    if not isinstance(answer, (Known, Approximate)) or not isinstance(answer.value, Quantity):
        return answer
    scaled = Quantity(answer.value.value * by, unit if unit is not None else answer.value.unit)
    return Known(scaled) if isinstance(answer, Known) else Approximate(scaled, answer.method)


def _agrees(answer: Answer[Reading], expected: object) -> bool:
    if isinstance(answer, Known):
        return type(answer.value) is type(expected) and answer.value == expected
    if isinstance(answer, Approximate):
        found = answer.value
        if isinstance(found, Quantity) and isinstance(expected, Quantity) and found.unit == expected.unit:
            return abs(found.value - expected.value) <= Fraction(1, 10**6) * max(Fraction(1), abs(expected.value))
        if isinstance(found, tuple) and isinstance(expected, tuple) and len(found) == len(expected):
            return all(_agrees(Approximate(f, answer.method), e) for f, e in zip(found, expected))
    return False


def _agree(a: object, b: object, tolerance: float, floor: float) -> bool:
    """Whether two answers are the same within the run's tolerance."""
    if a == b:
        return True
    if not isinstance(a, (Known, Approximate)) or not isinstance(b, (Known, Approximate)):
        return False
    if not isinstance(a, Approximate) and not isinstance(b, Approximate):
        return False  # two exact answers that differ, differ

    def close(one: object, two: object) -> bool:
        if isinstance(one, Quantity) and isinstance(two, Quantity):
            if one.unit != two.unit:
                return False
            x, y = float(one.value), float(two.value)
            return abs(x - y) <= tolerance * max(abs(x), abs(y)) + floor
        if isinstance(one, tuple) and isinstance(two, tuple):
            return len(one) == len(two) and all(close(p, q) for p, q in zip(one, two))
        return bool(one == two)  # a flag or a choice, exact in one history and approximate in another

    return close(a.value, b.value)


def _reopened(engine: Engine, saved: Saved) -> Branch:
    """One saved history as the opening of a run, refused if it belongs to another description."""
    opening = saved.branch()
    declared = {*engine.facts, *engine.record_units}
    carried = {*opening.values, *opening.lost}
    histories = {f"{event.key}.history" for event in engine.events}
    foreign = sorted(carried - declared - set(engine.signals) - histories)
    absent = sorted(declared - carried - set(engine.recovered))
    if foreign or absent:
        raise ValueError(
            "The saved state was written for another description. "
            + (f"It carries {', '.join(foreign)}, which this run does not declare. " if foreign else "")
            + (f"It lacks {', '.join(absent)}." if absent else "")
        )
    differing = sorted(
        key
        for key in {*saved.parameters, *engine.parameters}
        if saved.parameters.get(key) != engine.parameters.get(key)
    )
    if differing:
        raise ValueError(
            "The saved state was written under other parameters: "
            + ", ".join(
                f"{key} was {saved.parameters.get(key)} and is now {engine.parameters.get(key)}"
                for key in differing
            )
            + ". Resume with the run that saved it."
        )
    return opening


def execute(run: Run, until: Quantity | None = None, saved: Saved | None = None) -> Result:
    """Advance a run, from its start or from a saved state, and return what happened."""
    engine = Engine(run)
    refused = engine.refusals()
    if refused:
        raise ExecutionRefused(run.label, refused)
    assert run.until is not None
    horizon = engine._duration(until if until is not None else run.until, "the horizon")
    if saved is None:
        openings = [engine.open()]
    else:
        if saved.time.unit != engine.time:
            raise ValueError(f"The saved state is timed in {saved.time.unit}. The run uses {engine.time}.")
        engine.used |= saved.methods
        openings = []
        for one in saved.each():
            engine.used |= one.methods
            if one.time != saved.time:
                raise ValueError("The histories in the saved state were saved at different times.")
            openings.append(_reopened(engine, one))
    opening = openings[0]
    start = opening.time
    if horizon < start:
        raise ValueError(f"The horizon {engine.quantity(horizon)} is before {engine.quantity(start)}.")
    branches = sorted(
        (branch for one in openings for branch in engine.execute(one, horizon)),
        key=lambda branch: branch.choices,
    )
    return Result(run, engine, [History(engine, b, start, horizon) for b in branches], start, horizon)


__all__ += ["shown", "Severity"]

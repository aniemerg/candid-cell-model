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
from collections.abc import Mapping
from dataclasses import dataclass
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
from cellmodel.description import ConditionInfo, Nothing, StartValue, nothing
from cellmodel.engine import Branch, Engine, Lost, Occurrence, Segment, Values, Wait, _shifted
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
    """One history at one instant, with everything needed to continue it.

    It holds the persistent values, the carried parameters, each pending wait
    and its progress, which opportunities are spent, any rates being held and
    so the phase of sensing, what was lost and why, the choices already made
    and the occurrences so far. It is taken after everything due at its
    instant has settled, so resuming replays none of it.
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
    inexact_since: Fraction | None

    def branch(self) -> Branch:
        return Branch(
            time=self.time.value,
            values=dict(self.values),
            waits={k: Wait(q.value, counting) for k, (q, counting) in self.waits.items()},
            lost=dict(self.lost),
            gaps={k: list(v) for k, v in self.gaps.items()},
            approx=dict(self.approx),
            spent=set(self.spent),
            armed=dict(self.armed),
            retired=set(self.retired),
            blocked=dict(self.blocked),
            held=None if self.held is None else dict(self.held),
            log=list(self.occurrences),
            choices=self.choices,
            inexact_since=self.inexact_since,
            opening=dict(self.values),
        )

    def to_json(self) -> str:
        """The saved state as text. :meth:`from_json` reads it back exactly."""
        plain_lost = {k: _lost_out(v) for k, v in self.lost.items()}
        return json.dumps(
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
                "blocked": {k: _lost_out(v) for k, v in self.blocked.items()},
                "choices": list(self.choices),
                "inexact_since": None if self.inexact_since is None else str(self.inexact_since),
            },
            indent=2,
            sort_keys=True,
        )

    @staticmethod
    def from_json(text: str) -> Saved:
        raw = json.loads(text)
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
            blocked={k: _lost_in(v) for k, v in raw["blocked"].items()},
            choices=tuple(raw["choices"]),
            inexact_since=None if raw["inexact_since"] is None else Fraction(raw["inexact_since"]),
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
            slope, _ = self.engine.slope_function(segment.start, segment.slope, segment.mode, keys)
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
            return None if first is None else (dict(self.branch.opening), first)
        segment = self._segment(time, before)
        return None if segment is None else (self._values(segment, time), segment)

    def _approximate(self, keys: set[str] | frozenset[str], time: Fraction) -> bool:
        approx = self.branch.approx
        return any(key in approx and approx[key] < time for key in keys)

    def _exact_time(self, time: Fraction) -> bool:
        since = self.branch.inexact_since
        return since is None or time < since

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
            return Known(times) if all(o.exact for o in when) else Approximate(times, how)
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
            return Approximate(value, how) if self._approximate(reads, time) else Known(value)
        if key in engine.recovered:
            snapshot = engine.snapshot(values, segment.mode)
            recovered = snapshot.get(key)
            if isinstance(recovered, Quantity):
                reads = self._through_balances({key}, segment)
                if self._approximate(reads, time):
                    return Approximate(recovered, how)
                return Known(recovered)
            return self._unrecovered(key, values, segment)
        if key not in values:
            return self._why_lost(key, time)
        carried = values[key]
        assert not isinstance(carried, Unknown)
        if isinstance(carried, Quantity) and self._approximate({key}, time):
            return Approximate(carried, how)
        return Known(carried)

    def _through_balances(self, reads: set[str], segment: Segment) -> set[str]:
        if reads.intersection(self.engine.recovered):
            for key in segment.mode.balances:
                reads = reads | set(self.engine.balances[key].reads)
        return reads

    def _unrecovered(self, key: str, values: Values, segment: Segment) -> Answer[Reading]:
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
        balances = {name: probing(name) for name in segment.mode.balances}
        answer = linear.solve(asked, fact.unit, balances, engine.free)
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
        if segment.numeric and time != segment.t0:
            rates = engine.rates(engine.snapshot(values, segment.mode), segment.mode)
        else:
            rates = segment.rates
        if key in segment.mode.retired:
            return Inapplicable(f"{key} has ended. Its stopping condition was met.")
        rate = rates.get(key)
        if rate is None:
            blocked = self.branch.blocked.get(key)
            if blocked is not None:
                return Unknown(blocked.reason, blocked.needs)
            asked = [f for f in self.branch.findings if key in f.where]
            if asked:
                return Unknown(f"{asked[0].question} {asked[0].because}", asked[0].needed)
            return Unknown(f"The rate of {key} reads a value that is not known.")
        if segment.numeric and self._approximate(self._through_balances(set(engine.depends[key]), segment), time):
            return Approximate(rate, engine.method_text())
        return Known(rate)

    def first_time(self, condition: ConditionInfo) -> Answer[Quantity | Nothing]:
        """The first instant in the run at which a condition holds."""
        engine = self.engine
        holds = condition.holds
        assert holds is not None

        def timed(time: Fraction) -> Answer[Quantity | Nothing]:
            at = engine.quantity(time)
            return Known(at) if self._exact_time(time) else Approximate(at, engine.method_text())

        def judged(segment: Segment, time: Fraction) -> bool | None:
            return holds(engine.snapshot(self._values(segment, time), segment.mode))

        for segment in self.branch.segments:
            now = judged(segment, segment.t0)
            if now is None:
                return Unknown(
                    f"The condition reads a value that is not known from {engine.quantity(segment.t0)}."
                )
            if now:
                return timed(segment.t0)
            if segment.t1 == segment.t0:
                continue
            if not segment.numeric:
                eps = engine.epsilon(self.until)
                points = [
                    engine.snapshot(_shifted(segment.start, segment.slope, k * eps), segment.mode)
                    for k in range(2)
                ]
                offsets: set[Fraction] = set()
                for margin in condition.margins:
                    assert margin.value is not None
                    g0, g1 = margin.value(points[0]), margin.value(points[1])
                    if g0 is None or g1 is None or g1.value == g0.value:
                        continue
                    offset = -g0.value * eps / (g1.value - g0.value)
                    if 0 < offset <= segment.t1 - segment.t0:
                        offsets.add(offset)
                for offset in sorted(offsets):
                    if judged(segment, segment.t0 + offset):
                        return timed(segment.t0 + offset)
                continue
            earlier = segment.t0
            for later, _ in segment.steps[1:]:
                if judged(segment, later):
                    low, high = earlier, later
                    for _ in range(50):
                        middle = (low + high) / 2
                        if judged(segment, middle):
                            high = middle
                        else:
                            low = middle
                    return Approximate(
                        engine.quantity(Fraction(float(high))), engine.method_text()
                    )
                earlier = later
        return Known(nothing)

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
            blocked=dict(branch.blocked),
            choices=branch.choices,
            inexact_since=branch.inexact_since,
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
        found: dict[tuple[str, tuple[str, ...]], Diagnostic] = {}
        for history in histories:
            for finding in history.branch.findings:
                found.setdefault((finding.code, finding.where), finding)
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

    def _merged[V](self, answers: list[tuple[str, V]]) -> V | Alternatives[Reading]:
        first = answers[0][1]
        if all(answer == first for _, answer in answers):
            return first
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
        return self._merged([(h.label, h.answer(key, time, before)) for h in self.histories])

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
        return self._merged([(h.label, h.first_time(info)) for h in self.histories])

    def change(
        self, what: KeyLike, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> Answer[Reading]:
        """How much an amount or a record changed over an interval."""
        later = self.value(what, until)
        earlier = self.value(what, since if since is not None else self.start)
        return _difference(later, earlier, self.engine.method_text())

    def transfers(
        self, fact: KeyLike, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> dict[str, Answer[Reading]]:
        """Which transfers account for the change in one amount over an interval.

        Each flow, cycle and law that changes the amount is listed with its
        signed contribution. The amounts come from the same accepted work
        that changed the stock, so a report cannot drift from the balance.
        """
        key = key_of(fact)
        found: dict[str, Answer[Reading]] = {}
        for source, changes in self.engine.effects.items():
            per = sum((p for target, p in changes if target == key), Fraction(0))
            if per == 0:
                continue
            record = changes[-1][0]
            moved = self.change(record, since=since, until=until)
            found[source] = _scaled(moved, per, self.engine.facts[key].unit)
        return found

    def unaccounted(
        self, fact: KeyLike, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> Answer[Reading]:
        """The change in an amount that no transfer accounts for. It should be zero."""
        left = self.change(fact, since=since, until=until)
        how = self.engine.method_text()
        for moved in self.transfers(fact, since=since, until=until).values():
            left = _difference(left, moved, how)
        return left

    def charge_crossed(
        self, boundary: str, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> Answer[Reading]:
        """Net positive charge carried outward across a boundary over an interval.

        It is the declared charge of each crossing multiplied by the work
        accepted. The unit is the unit of the amounts that crossed, counted
        in elementary charges.
        """
        how = self.engine.method_text()
        total: Answer[Reading] | None = None
        for source, per in sorted(self.engine.model.crossing_charge(boundary).items()):
            record = self.engine.effects[source][-1][0]
            part = _scaled(self.change(record, since=since, until=until), per, None)
            total = part if total is None else _difference(total, _scaled(part, Fraction(-1), None), how)
        return total if total is not None else Inapplicable(f"Nothing crosses {boundary}.")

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

    def saved(self, history: int = 0) -> Saved:
        """The state at the end of this run, ready for :meth:`Run.resume`."""
        return self.histories[history].saved(self.run)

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


def execute(run: Run, until: Quantity | None = None, saved: Saved | None = None) -> Result:
    """Advance a run, from its start or from a saved state, and return what happened."""
    engine = Engine(run)
    refused = engine.refusals()
    if refused:
        raise ExecutionRefused(run.label, refused)
    assert run.until is not None
    horizon = engine._duration(until if until is not None else run.until, "the horizon")
    if saved is None:
        opening = engine.open()
    else:
        if saved.time.unit != engine.time:
            raise ValueError(f"The saved state is timed in {saved.time.unit}. The run uses {engine.time}.")
        opening = saved.branch()
        declared = {*engine.facts, *engine.record_units}
        carried = {*opening.values, *opening.lost}
        foreign = sorted(carried - declared - set(engine.signals))
        absent = sorted(declared - carried - set(engine.recovered))
        if foreign or absent:
            raise ValueError(
                "The saved state was written for another description. "
                + (f"It carries {', '.join(foreign)}, which this run does not declare. " if foreign else "")
                + (f"It lacks {', '.join(absent)}." if absent else "")
            )
    start = opening.time
    if horizon < start:
        raise ValueError(f"The horizon {engine.quantity(horizon)} is before {engine.quantity(start)}.")
    branches = engine.execute(opening, horizon)
    return Result(run, engine, [History(engine, b, start, horizon) for b in branches], start, horizon)


__all__ += ["shown", "Severity"]

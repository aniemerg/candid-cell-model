"""A floating-point core for descriptions that are plain kinetics. A prototype.

The engine in :mod:`cellmodel.engine` works out every rate as an exact
fraction and steps with an explicit method. That reproduces the edition's
tables. It cannot run a model with thousands of reactions and time constants
from milliseconds to days. This module is the other end of the trade: the same
description, compiled once to floating-point source and integrated by a stiff
solver.

It runs only what needs no decision at an instant: stocks, flows and cycles
whose rates are formulas with no condition. A description with an event, a
wait, a control, a sharing policy, a balance, a law, a supplied change or a
sensing schedule is refused here, with the reasons, and still runs on the
engine.

    found = integrate(run)
    found.value(stock, at=3600 * s)      # Approximate, and it names its method

Every amount a rate changes is approximate and says so. An amount that
nothing changes is known exactly. SciPy does the integration, so this module
needs the ``stiff`` dependency group.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any

from cellmodel.answers import Approximate, Known, Unknown
from cellmodel.description import ExtentDecl, FlowDecl
from cellmodel.engine import Engine
from cellmodel.expr import Function, NotCompiled
from cellmodel.model import Diagnostic, ExecutionRefused, Run, Severity, key_of
from cellmodel.units import Quantity, Unit

METHODS = ("Radau", "BDF", "LSODA")
"""Radau takes one step at a time and holds its tolerance over a run. BDF is faster and drifts further."""
NOTHING = 1e-3
"""An amount below this part of the tolerance times its largest size is reported as none (C47)."""
SMALLEST_SCALE = 1e-12
"""Before the run, no amount's size is counted below this part of the largest starting amount."""


class NotKinetics(ValueError):
    """The description needs a decision at some instant, so the engine has to run it."""

    def __init__(self, label: str, reasons: Sequence[str]) -> None:
        self.label, self.reasons = label, tuple(reasons)
        listed = "\n".join(f"- {r}" for r in reasons)
        super().__init__(
            f"Run {label!r} is not plain kinetics, so the floating-point core does not run it.\n{listed}\n"
            "It still runs on the engine: run.execute()."
        )


class _Source:
    """Writes formulas as Python source over a list of floats named ``y``."""

    def __init__(self, index: dict[str, int], fixed: dict[str, float], parameters: dict[str, float]) -> None:
        self.index, self.fixed, self.parameters = index, fixed, parameters
        self.helpers: dict[str, Callable[..., float]] = {}
        self.lines: list[str] = []

    def fact(self, key: str) -> str:
        if key in self.index:
            return f"y[{self.index[key]}]"
        if key in self.fixed:
            return repr(self.fixed[key])
        raise NotCompiled(f"{key} is not an amount with a known start.")

    def parameter(self, key: str, declared: Quantity) -> str:
        return repr(self.parameters.get(key, float(declared.value)))

    def number(self, value: Fraction) -> str:
        return repr(float(value))

    def call(self, function: Function[..., Any], arguments: list[tuple[str, Unit]]) -> str:
        """An author's function is called on quantities, as it was declared, and read back as a float."""
        name = f"_call{len(self.helpers)}"
        units = [unit for _, unit in arguments]
        body = function.body

        def helper(*values: float) -> float:
            result = body(*(Quantity(Fraction(v), u) for v, u in zip(values, units)))
            return float(result.value)

        self.helpers[name] = helper
        return f"{name}({', '.join(code for code, _ in arguments)})"

    def varies(self, key: str) -> bool:
        return key in self.index

    def let(self, code: str) -> str:
        """Name an intermediate value, so a long derivative is written once."""
        name = f"t{len(self.lines)}"
        self.lines.append(f"    {name} = {code}")
        return name

    def slope_of(self, function: Function[..., Any], arguments: list[tuple[str, Unit]], which: int) -> str:
        """How an author's function changes with one argument, measured by a small difference.

        The solver uses this only to choose its next guess. An inexact slope
        costs it work and does not change the answer it accepts.
        """
        name = f"_slope{len(self.helpers)}"
        units = [unit for _, unit in arguments]
        body = function.body

        def at(values: tuple[float, ...]) -> float:
            return float(body(*(Quantity(Fraction(v), u) for v, u in zip(values, units))).value)

        def helper(*values: float) -> float:
            here = values[which]
            step = 1e-6 * abs(here) if here != 0 else 1e-9
            up = (*values[:which], here + step, *values[which + 1 :])
            down = (*values[:which], here - step, *values[which + 1 :]) if here != 0 else values
            return (at(up) - at(down)) / (up[which] - down[which])

        self.helpers[name] = helper
        return f"{name}({', '.join(code for code, _ in arguments)})"


@dataclass
class Trajectory:
    """What the floating-point core found. Smaller than a :class:`cellmodel.result.Result`."""

    label: str
    time: Unit
    start: Fraction
    until: Fraction
    method: str
    units: dict[str, Unit]
    index: dict[str, int]
    fixed: dict[str, Quantity]
    rate_index: dict[str, int]
    rate_units: dict[str, Unit]
    nothing: list[float] = field(default_factory=list)
    """The size below which each amount cannot be told from none, and is reported as none."""
    findings: list[Diagnostic] = field(default_factory=list)
    steps: int = 0
    evaluations: int = 0
    _dense: Callable[[float], Any] | None = None
    _rates: Callable[[list[float]], list[float]] | None = None
    _reached: float = 0.0

    @property
    def status(self) -> str:
        return "open" if self.findings else "settled"

    def _state(self, at: Quantity | None) -> tuple[list[float], float] | None:
        when = float(self.until if at is None else self._time(at))
        if self._dense is None or when > self._reached or when < float(self.start):
            return None
        return [float(v) for v in self._dense(when)], when

    def _time(self, at: Quantity) -> Fraction:
        if at.unit != self.time:
            raise ValueError(f"The run is timed in {self.time}. {at} is in {at.unit}.")
        return at.value

    def value(self, fact: object, at: Quantity | None = None) -> Known[Quantity] | Approximate[Quantity] | Unknown:
        """An amount at one time. The end of the run if ``at`` is not given."""
        key = key_of(fact)  # type: ignore[arg-type]
        if key in self.fixed:
            return Known(self.fixed[key])
        if key not in self.index:
            raise KeyError(f"{key} is not an amount of this run.")
        found = self._state(at)
        if found is None:
            return Unknown(
                f"The integration stopped at {self._reached} {self.time}.", "A run that reaches that time."
            )
        size = found[0][self.index[key]]
        if abs(size) <= self.nothing[self.index[key]]:
            size = 0.0  # rounding near an empty stock, of either sign
        return Approximate(Quantity(Fraction(size), self.units[key]), self.method)

    def rate(self, work: object, at: Quantity | None = None) -> Approximate[Quantity] | Unknown:
        """The rate of one flow or cycle at one time."""
        key = key_of(work)  # type: ignore[arg-type]
        found = self._state(at)
        if found is None or self._rates is None:
            return Unknown(
                f"The integration stopped at {self._reached} {self.time}.", "A run that reaches that time."
            )
        value = self._rates(found[0])[self.rate_index[key]]
        return Approximate(Quantity(Fraction(value), self.rate_units[key]), self.method)


class Kinetics:
    """One run, compiled. Build it once and integrate it as often as needed."""

    def __init__(self, run: Run) -> None:
        self.run = run
        engine = self.engine = Engine(run)
        refused = engine.refusals()
        if refused:
            raise ExecutionRefused(run.label, refused)
        reasons = self._reasons()
        if reasons:
            raise NotKinetics(run.label, reasons)
        opening = engine.open()
        if opening.lost:
            raise NotKinetics(run.label, [lost.reason for lost in opening.lost.values()])

        changed = sorted(
            {
                fact
                for key in engine.governed
                for fact, _ in engine.effects[key]
                if fact in engine.facts
            }
        )
        self.index = {key: i for i, key in enumerate(changed)}
        amounts = {k: v for k, v in opening.values.items() if isinstance(v, Quantity) and k in engine.facts}
        self.units = {key: amounts[key].unit for key in changed}
        self.fixed = {key: value for key, value in amounts.items() if key not in self.index}
        self.start = [float(amounts[key].value) for key in changed]
        self.keys = list(engine.governed)
        self.rate_units = {key: engine.governed[key].rate.unit for key in self.keys}

        source = _Source(
            self.index,
            {key: float(value.value) for key, value in self.fixed.items()},
            {key: float(value.value) for key, value in engine.parameters.items() if isinstance(value, Quantity)},
        )
        failed: list[str] = []
        lines: list[str] = []
        for j, key in enumerate(self.keys):
            code = engine.governed[key].rate.code
            assert code is not None  # a rate with a condition was refused above
            try:
                lines.append(f"    v{j} = {code(source)}")
            except NotCompiled as error:
                failed.append(f"The rate of {key} has no floating-point form: {error}")
        if failed:
            raise NotKinetics(run.label, failed)

        terms: list[list[str]] = [[] for _ in changed]
        for j, key in enumerate(self.keys):
            for fact, per in engine.effects[key]:
                if fact in self.index:
                    terms[self.index[fact]].append(f"{'+' if per > 0 else '-'} {float(abs(per))!r} * v{j}")
        slopes = ", ".join(" ".join(t) if t else "0.0" for t in terms)
        text = "\n".join(
            [
                "def slope(t, y):",
                "    y = y.tolist()",
                *lines,
                f"    return [{slopes}]",
                "",
                "def rates(y):",
                *lines,
                f"    return [{', '.join(f'v{j}' for j in range(len(self.keys)))}]",
            ]
        )
        # How every rate of change responds to every amount it reads, written out once.
        # A stiff solver needs it, and measuring it by differences fails for amounts near nothing.
        entries: dict[tuple[int, int], list[str]] = {}
        for key in self.keys:
            diff = engine.governed[key].rate.diff
            assert diff is not None
            _, partials = diff(source)
            for fact, per in engine.effects[key]:
                if fact not in self.index:
                    continue
                for read, slope in partials.items():
                    column = int(read[2:-1])  # the name of an amount is y[column]
                    sign = "+" if per > 0 else "-"
                    entries.setdefault((column, self.index[fact]), []).append(f"{sign} {float(abs(per))!r} * {slope}")
        order = sorted(entries)
        self.columns = [column for column, _ in order]
        self.rows = [row for _, row in order]
        text += "\n".join(
            [
                "",
                "",
                "def jacobian(t, y):",
                "    y = y.tolist()",
                *source.lines,
                f"    return [{', '.join(' '.join(entries[k]) for k in order)}]",
            ]
        )
        namespace: dict[str, Any] = dict(source.helpers)
        exec(compile(text, f"<kinetics of {run.label}>", "exec"), namespace)  # noqa: S102
        self.slope: Callable[[float, Any], list[float]] = namespace["slope"]
        self.rates: Callable[[list[float]], list[float]] = namespace["rates"]
        self._entries: Callable[[float, Any], list[float]] = namespace["jacobian"]

    def _reasons(self) -> list[str]:
        """Everything in the description that needs the engine."""
        engine, reading = self.engine, self.run.interpretation
        found: list[str] = []

        def some(what: str, keys: Sequence[str]) -> None:
            if keys:
                shown = ", ".join(sorted(keys)[:3]) + (" and others" if len(keys) > 3 else "")
                found.append(f"It has {what}: {shown}.")

        some("events", [e.key for e in engine.events])
        some("laws", list(engine.laws))
        some("balances", list(engine.balances))
        some("values that balances must determine", engine.recovered)
        some("controls", [c for controls in engine.controls.values() for c in controls])
        some("sharing policies", [s for shares in engine.shares.values() for s in shares])
        some("signals", list(engine.signals))
        some("values supplied at a later time", sorted(engine.supplied))
        some(
            "rates switched by a condition",
            [key for key, declared in engine.governed.items() if declared.rate.code is None],
        )
        some(
            "work with a stopping condition",
            [k for k, d in engine.governed.items() if isinstance(d, ExtentDecl) and d.until is not None],
        )
        some(
            "flows to or from outside whose far end is a fact",
            [
                k
                for k, d in engine.governed.items()
                if isinstance(d, FlowDecl) and not any(f in engine.facts for f, _ in engine.effects[k])
            ],
        )
        if reading.response != "continuous" or reading.sense_every is not None:
            found.append("Its rates are sensed on a schedule and held between.")
        if reading.step is not None:
            found.append("It asks for a fixed numerical step.")
        return found

    def jacobian(self, t: float, y: Any) -> Any:
        """How each rate of change responds to each amount, as a sparse matrix."""
        from scipy.sparse import csc_matrix  # type: ignore[import-untyped]

        size = len(self.start)
        return csc_matrix((self._entries(t, y), (self.rows, self.columns)), shape=(size, size))

    def tolerances(self, relative: float) -> list[float]:
        """The error allowed in each amount when it is near nothing.

        The solver allows an error of the tolerance times the amount, plus this.
        It is the tolerance times a thousandth of the amount's starting size, so
        an amount is followed to the tolerance until it has fallen a thousandfold.
        An amount that starts at nothing is counted as a trillionth of the
        largest starting amount, which leaves it followed to the tolerance from
        almost nothing up.
        """
        largest = max((abs(v) for v in self.start), default=0.0)
        if largest == 0:
            return [1e-30] * len(self.start)
        return [relative * NOTHING * max(abs(v), SMALLEST_SCALE * largest) for v in self.start]

    def integrate(self, until: Quantity | None = None, *, method: str = "Radau") -> Trajectory:
        """Follow every amount from the start of the run to ``until``."""
        from scipy.integrate import solve_ivp  # type: ignore[import-untyped]

        if method not in METHODS:
            raise ValueError(f"The method is one of {', '.join(METHODS)}, not {method!r}.")
        engine, run = self.engine, self.run
        assert run.until is not None
        horizon = engine._duration(until if until is not None else run.until, "the horizon")
        relative = float(run.interpretation.tolerance)
        text = (
            f"stiff numerical integration ({method}) in floating point, "
            f"to a relative tolerance of {relative:g} at each step"
        )
        found = Trajectory(
            run.label,
            engine.time,
            Fraction(0),
            horizon,
            text,
            self.units,
            self.index,
            self.fixed,
            {key: j for j, key in enumerate(self.keys)},
            self.rate_units,
            [0.0] * len(self.start),
            _rates=self.rates,
        )
        if not self.start or horizon == 0:
            start = list(self.start)
            found._dense = lambda _when: start
            found._reached = float(horizon)
            return found
        jacobian: Callable[[float, Any], Any] = self.jacobian
        if method == "LSODA":  # it takes a full matrix
            jacobian = lambda t, y: self.jacobian(t, y).toarray()  # noqa: E731
        allowed = self.tolerances(relative)
        try:
            solved = solve_ivp(
                self.slope,
                (0.0, float(horizon)),
                self.start,
                method=method,
                rtol=relative,
                atol=allowed,
                dense_output=True,
                jac=jacobian,
            )
            reached, message = float(solved.t[-1]), str(solved.message)
            finished = bool(solved.success) and all(math.isfinite(v) for v in solved.y[:, -1])
        except (ArithmeticError, ValueError, RuntimeError) as error:
            solved, reached, finished = None, 0.0, False
            message = f"A rate could not be evaluated: {error}"
        if solved is not None:
            found._dense = solved.sol
            found._reached = reached
            # What cannot be told from none is judged against the largest each amount has been,
            # and is never finer than the error the solver was allowed near nothing.
            found.nothing = [
                max(floor, relative * NOTHING * max(abs(first), float(abs(row).max())))
                for floor, first, row in zip(allowed, self.start, solved.y)
            ]
            found.steps = len(solved.t) - 1
            found.evaluations = int(solved.nfev)
        if solved is not None and finished:
            # A rate that does not slow as its source empties takes the amount below zero.
            # What happens at an empty stock is decided at that instant, which is the engine's work.
            below = [
                (int((row < -floor).argmax()), key)
                for key, floor, row in zip(self.index, found.nothing, solved.y)
                if bool((row < -floor).any())
            ]
            if below:
                step = min(below)[0]
                emptied: list[tuple[float, str]] = []
                for found_at, key in below:
                    if found_at != step:
                        continue
                    row, floor = self.index[key], found.nothing[self.index[key]]
                    low, high = float(solved.t[max(step - 1, 0)]), float(solved.t[step])
                    for _ in range(60):  # the solver's own interpolant says where in the step it emptied
                        middle = (low + high) / 2
                        if float(solved.sol(middle)[row]) < -floor:
                            high = middle
                        else:
                            low = middle
                    emptied.append((low, key))
                when, key = min(emptied)
                found._reached = when
                found.findings.append(
                    Diagnostic(
                        "overdrawn-stock",
                        Severity.OPEN,
                        (key,),
                        f"What happens when {key} is empty?",
                        f"At about {when:g} {engine.time} {key} is empty and a rate still takes from it. "
                        "The floating-point core follows rates and decides nothing at an instant.",
                        "The engine, run.execute(), which stops at the instant the stock empties.",
                        at=engine.quantity(Fraction(when)),
                    )
                )
        if not finished:
            found.findings.append(
                Diagnostic(
                    "integration-stopped",
                    Severity.OPEN,
                    (run.label,),
                    f"What happens after {reached:g} {engine.time}?",
                    f"The stiff solver stopped there. {message}",
                    "A description the solver can follow, or the engine, which locates what happens at an instant.",
                    at=engine.quantity(Fraction(reached)),
                )
            )
        return found


def integrate(run: Run, until: Quantity | None = None, *, method: str = "Radau") -> Trajectory:
    """Run a description that is plain kinetics on the floating-point core."""
    return Kinetics(run).integrate(until, method=method)

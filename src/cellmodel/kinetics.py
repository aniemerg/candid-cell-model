"""A floating-point core for descriptions that are plain kinetics. A prototype.

The engine in :mod:`cellmodel.engine` works out every rate as an exact
fraction and steps with an explicit method. That reproduces the edition's
tables. It cannot run a model with thousands of reactions and time constants
from milliseconds to days. This module is the other end of the trade: the same
description, compiled once to floating-point source and integrated by a stiff
solver.

It runs only what needs no decision at an instant: stocks, flows and cycles
whose rates are formulas with no condition. A description with an event, a
wait, a control, a sharing policy, a law, a supplied change or a sensing
schedule is refused here, with the reasons, and still runs on the engine.

    found = integrate(run)
    found.value(stock, at=3600 * s)      # Approximate, and it names its method

A rate may also read an unknown that the balances and a published objective
choose. The engine chooses afresh at every evaluation, in exact fractions.
Here the choice is made by HiGHS at the start of each window and held to its
end. That is a numerical method, named in every answer, and its error falls
with the window.

    found = integrate(run, choose_every=Fraction(1, 100) * h)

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

from cellmodel.answers import Approximate, Bounded, Known, Unknown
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
CLOSE = 1e-6
"""Two ends of a chosen rate's range closer than this part of the problem's size are one value."""
SLACK = 1e-9
"""A later aim may give up this part of an earlier aim's best value. A float cannot hold it exactly."""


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

    def __init__(
        self,
        index: dict[str, int],
        fixed: dict[str, float],
        parameters: dict[str, float],
        held: dict[str, int],
    ) -> None:
        self.index, self.fixed, self.parameters, self.held = index, fixed, parameters, held
        self.helpers: dict[str, Callable[..., float]] = {}
        self.lines: list[str] = []
        self.read: set[str] = set()
        """The chosen unknowns that some rate reads."""

    def chosen(self, key: str) -> bool:
        return key in self.held

    def fact(self, key: str) -> str:
        if key in self.index:
            return f"y[{self.index[key]}]"
        if key in self.held:
            self.read.add(key)
            return f"u[{self.held[key]}]"
        if key in self.fixed:
            return repr(self.fixed[key])
        raise NotCompiled(f"{key} is not an amount with a known start.")

    def parameter(self, key: str, declared: Quantity) -> str:
        return repr(self.parameters.get(key, float(declared.value)))

    def number(self, value: Fraction) -> str:
        return repr(float(value))

    @staticmethod
    def _evaluate(function: Function[..., Any], arguments: list[tuple[str, Unit]]) -> Callable[..., float]:
        """Validate the declared unit at every evaluation, including slope probes."""
        units = [unit for _, unit in arguments]
        expected = units[function.arguments.index(function.units_of)]

        def at(*values: float) -> float:
            result = function.body(*(Quantity(Fraction(v), u) for v, u in zip(values, units)))
            return float(function._checked(result, expected).value)

        return at

    def call(self, function: Function[..., Any], arguments: list[tuple[str, Unit]]) -> str:
        name = f"_call{len(self.helpers)}"
        self.helpers[name] = self._evaluate(function, arguments)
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
        at = self._evaluate(function, arguments)

        def helper(*values: float) -> float:
            here = values[which]
            step = 1e-6 * abs(here) if here != 0 else 1e-9
            up = (*values[:which], here + step, *values[which + 1 :])
            down = (*values[:which], here - step, *values[which + 1 :]) if here != 0 else values
            return (at(*up) - at(*down)) / (up[which] - down[which])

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
    choices: int = 0
    """How many times the chosen rates were chosen."""
    _pieces: list[tuple[float, float, Callable[[float], Any], list[float] | None]] = field(default_factory=list)
    """Each window: where it starts and ends, the solver's interpolant, and the rates held through it."""
    _rates: Callable[[list[float], list[float]], list[float]] | None = None
    _range: Callable[[str, list[float]], tuple[float, float] | str] | None = None
    _held: dict[str, Unit] = field(default_factory=dict)
    _reached: float = 0.0

    @property
    def status(self) -> str:
        return "open" if self.findings else "settled"

    def _state(self, at: Quantity | None) -> tuple[list[float], list[float] | None] | None:
        """The amounts at one time, and the chosen rates held then."""
        when = float(self.until if at is None else self._time(at))
        if not self._pieces or when > self._reached or when < float(self.start):
            return None
        # A failed choice at a boundary supersedes the previous window's held rates.
        last_start, _, last_dense, last_held = self._pieces[-1]
        if last_held is None and when == last_start:
            return list(last_dense(when)), None
        for _, end, dense, held in self._pieces:
            if when <= end:
                return [float(v) for v in dense(when)], held
        return None

    def _time(self, at: Quantity) -> Fraction:
        if at.unit != self.time:
            raise ValueError(f"The run is timed in {self.time}. {at} is in {at.unit}.")
        return at.value

    def value(
        self, fact: object, at: Quantity | None = None
    ) -> Known[Quantity] | Approximate[Quantity] | Bounded[Quantity] | Unknown:
        """An amount at one time. The end of the run if ``at`` is not given."""
        key = key_of(fact)  # type: ignore[arg-type]
        if key in self.fixed:
            return Known(self.fixed[key])
        if key not in self.index and key not in self._held:
            raise KeyError(f"{key} is not an amount of this run.")
        found = self._state(at)
        if found is None:
            return Unknown(
                f"The integration stopped at {self._reached} {self.time}.", "A run that reaches that time."
            )
        if key in self._held:
            assert self._range is not None
            ends = self._range(key, found[0])
            if isinstance(ends, str):
                return Unknown(ends, "Balances and bounds that some rates satisfy.")
            least, most = ends
            unit = self._held[key]
            if most - least > CLOSE * max(abs(least), abs(most)):
                # The ends are as HiGHS found them, to its own tolerance.
                return Bounded(Quantity(Fraction(least), unit), Quantity(Fraction(most), unit))
            return Approximate(Quantity(Fraction((least + most) / 2), unit), self.method)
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
        amounts, held = found
        if held is None:
            return Unknown("No rates were chosen at this instant.", "A feasible, determined choice.")
        value = self._rates(amounts, held)[self.rate_index[key]]
        return Approximate(Quantity(Fraction(value), self.rate_units[key]), self.method)


class Kinetics:
    """One run, compiled. Build it once and integrate it as often as needed."""

    def __init__(self, run: Run) -> None:
        self.run = run
        engine = self.engine = Engine(run, check_relations=False)
        # With unknowns to choose, nothing here solves the balances in exact fractions: that does
        # not scale. A conflict at the start is found by the first choice, and reported there.
        engine.relations_checked = not engine.free
        refused = engine.refusals()
        if refused:
            raise ExecutionRefused(run.label, refused)
        reasons = self._reasons()
        if reasons:
            raise NotKinetics(run.label, reasons)
        if engine.free:
            supplied: dict[str, Any] = {
                key: value for key, value in run.state().items() if key not in engine.recovered
            }
        else:
            opening = engine.open()
            if opening.lost:
                raise NotKinetics(run.label, [lost.reason for lost in opening.lost.values()])
            supplied = dict(opening.values)

        changed = sorted(
            {
                fact
                for key in engine.governed
                for fact, _ in engine.effects[key]
                if fact in engine.facts
            }
        )
        self.index = {key: i for i, key in enumerate(changed)}
        amounts = {k: v for k, v in supplied.items() if isinstance(v, Quantity) and k in engine.facts}
        amounts.update({k: v for k, v in engine.constants.items() if isinstance(v, Quantity)})
        unstarted = [key for key in changed if key not in amounts]
        if unstarted:
            raise NotKinetics(run.label, [f"{key} has no known starting amount." for key in unstarted[:3]])
        self.units = {key: amounts[key].unit for key in changed}
        self.fixed = {key: value for key, value in amounts.items() if key not in self.index}
        # The unknowns that the balances and the objective choose, held between choices.
        self.unknowns = list(engine.free)
        self.held = {unknown.key: k for k, unknown in enumerate(self.unknowns)}
        self.bounds = [
            (
                None if unknown.low is None else float(unknown.low.value),
                None if unknown.high is None else float(unknown.high.value),
            )
            for unknown in self.unknowns
        ]
        self.start = [float(amounts[key].value) for key in changed]
        self.keys = list(engine.governed)
        self.rate_units = {key: engine.governed[key].rate.unit for key in self.keys}

        source = _Source(
            self.index,
            {key: float(value.value) for key, value in self.fixed.items()},
            {key: float(value.value) for key, value in engine.parameters.items() if isinstance(value, Quantity)},
            self.held,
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
        self.read = sorted(source.read)

        # Each balance as a row: a coefficient for each unknown it mentions, and what they add up to.
        self.rows_at: list[int] = []
        self.columns_at: list[int] = []
        coefficients: list[str] = []
        constants: list[str] = []
        for i, (key, relation) in enumerate(engine.balances.items()):
            assert relation.linear is not None
            try:
                level, among = relation.linear(source)
            except NotCompiled as error:
                failed.append(f"{key} has no floating-point form that is linear in the unknowns: {error}")
                continue
            constants.append(level)
            for unknown, weight in sorted(among.items()):
                self.rows_at.append(i)
                self.columns_at.append(self.held[unknown])
                coefficients.append(weight)
        weights: list[str] = []
        for aim in engine.aims:
            assert aim.linear is not None
            try:
                _, among = aim.linear(source)
            except NotCompiled as error:
                failed.append(f"The aim {aim.text} is not linear in the unknowns: {error}")
                continue
            weights.append("[" + ", ".join(among.get(unknown.key, "0.0") for unknown in self.unknowns) + "]")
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
                "def slope(t, y, u=()):",
                "    y = y.tolist()",
                *lines,
                f"    return [{slopes}]",
                "",
                "def rates(y, u=()):",
                *lines,
                f"    return [{', '.join(f'v{j}' for j in range(len(self.keys)))}]",
                "",
                "def system(y):",
                f"    return [{', '.join(coefficients)}], [{', '.join(constants)}]",
                "",
                "def aims(y):",
                f"    return [{', '.join(weights)}]",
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
                "def jacobian(t, y, u=()):",
                "    y = y.tolist()",
                *source.lines,
                f"    return [{', '.join(' '.join(entries[k]) for k in order)}]",
            ]
        )
        namespace: dict[str, Any] = dict(source.helpers)
        exec(compile(text, f"<kinetics of {run.label}>", "exec"), namespace)  # noqa: S102
        self.slope: Callable[..., list[float]] = namespace["slope"]
        self.rates: Callable[..., list[float]] = namespace["rates"]
        self._entries: Callable[..., list[float]] = namespace["jacobian"]
        self._system: Callable[[list[float]], tuple[list[float], list[float]]] = namespace["system"]
        self._aims: Callable[[list[float]], list[list[float]]] = namespace["aims"]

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
        some(
            "balances that apply only under a condition",
            [key for key, relation in engine.balances.items() if relation.during is not None],
        )
        placed = {unknown.key for unknown in engine.free} | set(engine.constants)
        some("unknowns that no balance mentions", [key for key in engine.recovered if key not in placed])
        if len(self.run.model.objectives()) > 1:
            found.append("It has two objectives and nothing says which comes first.")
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

    def jacobian(self, t: float, y: Any, u: Sequence[float] = ()) -> Any:
        """How each rate of change responds to each amount, as a sparse matrix."""
        from scipy.sparse import csc_matrix  # type: ignore[import-untyped]

        size = len(self.start)
        return csc_matrix((self._entries(t, y, u), (self.rows, self.columns)), shape=(size, size))

    # ----- rates that the balances and an objective choose -----------------------------------

    def _best(self, y: list[float]) -> tuple[dict[str, Any], float, str]:
        """The balances, the bounds, and each aim held at its best, as a question for HiGHS.

        The unknowns are measured in the second value, the size of the problem
        itself: HiGHS judges feasibility to an absolute tolerance, and the rates
        of a single cell can be far smaller than that in the units they are
        declared in. The third value says why there is no such state, if none.
        """
        from scipy.optimize import linprog  # type: ignore[import-untyped]
        from scipy.sparse import csr_matrix

        coefficients, constants = self._system(y)
        count = len(self.unknowns)
        # The largest right-hand side says how big the rates are. Where every one is zero, the
        # smallest bound does: the largest is often a stand-in for no bound at all.
        ends = [abs(end) for pair in self.bounds for end in pair if end]
        size = max((abs(c) for c in constants), default=0.0) or min(ends, default=0.0) or 1.0
        given: dict[str, Any] = {
            "bounds": [
                (None if low is None else low / size, None if high is None else high / size)
                for low, high in self.bounds
            ],
            "method": "highs",
        }
        if constants:
            given["A_eq"] = csr_matrix(
                (coefficients, (self.rows_at, self.columns_at)), shape=(len(constants), count)
            )
            given["b_eq"] = [-constant / size for constant in constants]
        if linprog([0.0] * count, **given).status == 2:
            return {}, size, "No rates satisfy the balances and the bounds together."
        rows: list[list[float]] = []
        most: list[float] = []
        for aim, weights in zip(self.engine.aims, self._aims(y)):
            cost = [-w for w in weights] if aim.most else list(weights)
            if rows:
                given["A_ub"], given["b_ub"] = rows, most
            found = linprog(cost, **given)
            if found.status == 3:
                return {}, size, f"Nothing limits how {'large' if aim.most else 'small'} {aim.text} can be."
            if found.status != 0:
                return {}, size, f"HiGHS did not find the best {aim.text}. {found.message}"
            # Every later question keeps this aim at its best, less what a float cannot hold.
            rows.append(cost)
            most.append(float(found.fun) + SLACK * max(1.0, abs(float(found.fun))))
        if rows:
            given["A_ub"], given["b_ub"] = rows, most
        return given, size, ""

    def _ends(self, given: dict[str, Any], size: float, key: str) -> tuple[float, float] | str:
        from scipy.optimize import linprog

        cost = [0.0] * len(self.unknowns)
        cost[self.held[key]] = 1.0
        low = linprog(cost, **given)
        cost[self.held[key]] = -1.0
        high = linprog(cost, **given)
        if low.status == 3 or high.status == 3:
            return f"Nothing limits {key}."
        if low.status != 0 or high.status != 0:
            return f"HiGHS did not find the range of {key}."
        return float(low.fun) * size, -float(high.fun) * size

    def range_of(self, key: str, y: list[float]) -> tuple[float, float] | str:
        """The least and the most one chosen unknown can be in this state, over the best states."""
        given, size, why = self._best(y)
        return why if why else self._ends(given, size, key)

    def choose(self, y: list[float]) -> tuple[list[float], tuple[str, tuple[str, ...], str, str] | None]:
        """A value for every chosen unknown that a rate reads, or the finding that stops the run."""
        chosen = [0.0] * len(self.unknowns)
        if not self.read:
            return chosen, None
        given, size, why = self._best(y)
        if why:
            code = "conflicting-balances" if why.startswith("No rates") else "unresolved-balances"
            needed = "A withdrawn relation, a wider bound, or a rule for this state."
            return chosen, (code, tuple(self.engine.balances), why, needed)
        for key in self.read:
            ends = self._ends(given, size, key)
            if isinstance(ends, str):
                return chosen, ("undecided-rate", (key,), ends, "A bound on it, or one more relation.")
            low, high = ends
            if high - low > CLOSE * max(size, abs(low), abs(high)):
                because = (
                    f"A rate reads {key}, and the balances and the objective leave it "
                    f"between {low:g} and {high:g}."
                )
                return chosen, ("undecided-rate", (key,), because, "One more relation, or a tie policy in the objective.")
            chosen[self.held[key]] = (low + high) / 2
        return chosen, None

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

    def integrate(
        self,
        until: Quantity | None = None,
        *,
        method: str = "Radau",
        choose_every: Quantity | None = None,
    ) -> Trajectory:
        """Follow every amount from the start of the run to ``until``.

        Where rates read unknowns that the balances and an objective choose,
        ``choose_every`` says how often they are chosen. They are held between.
        """
        import numpy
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
        window = float(horizon)
        if self.read:
            if choose_every is None:
                raise ValueError(
                    f"A rate reads {self.read[0]}, which the balances and the objective choose. "
                    "Say how often it is chosen: choose_every=..."
                )
            width = engine._duration(choose_every, "the time between choices")
            if width <= 0:
                raise ValueError("The time between choices must be more than nothing.")
            window = float(width)
            text += f", with the chosen rates found by HiGHS every {engine.quantity(width)} and held between"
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
            _range=self.range_of,
            _held={unknown.key: unknown.unit for unknown in self.unknowns},
        )
        jacobian: Callable[..., Any] = self.jacobian
        if method == "LSODA":  # it takes a full matrix
            jacobian = lambda t, y, u=(): self.jacobian(t, y, u).toarray()  # noqa: E731
        allowed = self.tolerances(relative)
        times: list[Any] = []
        values: list[Any] = []
        now, state = 0.0, list(self.start)
        reached, finished, message = 0.0, True, ""
        last = float(horizon)
        # Even a zero-duration query must make its opening choice before reporting a rate.
        while not found._pieces or now < last:
            held, trouble = self.choose(state)
            found.choices += 1
            if trouble is not None:
                code, where, because, needed = trouble
                found.findings.append(
                    Diagnostic(
                        code,
                        Severity.OPEN,
                        where,
                        f"What are the chosen rates at {now:g} {engine.time}?",
                        because,
                        needed,
                        at=engine.quantity(Fraction(now)),
                    )
                )
                # The amounts at this instant are still known, and so is the range of each unknown.
                def resting(_when: float, state: list[float] = state) -> list[float]:
                    return state

                found._pieces.append((now, now, resting, None))
                reached = now
                break
            if not self.start or last == 0:
                found._pieces.append((now, last, lambda _when: state, held))
                reached = last
                break
            stop = min(now + window, last)
            if last - stop < 1e-9 * window:
                stop = last
            try:
                solved = solve_ivp(
                    self.slope,
                    (now, stop),
                    state,
                    method=method,
                    rtol=relative,
                    atol=allowed,
                    dense_output=True,
                    jac=jacobian,
                    args=(held,),
                )
            except (ArithmeticError, ValueError, RuntimeError) as error:
                finished, message = False, f"A rate could not be evaluated: {error}"
                break
            found._pieces.append((now, float(solved.t[-1]), solved.sol, held))
            times.append(solved.t)
            values.append(solved.y)
            found.steps += len(solved.t) - 1
            found.evaluations += int(solved.nfev)
            reached = float(solved.t[-1])
            if not solved.success or not all(math.isfinite(v) for v in solved.y[:, -1]):
                finished, message = False, str(solved.message)
                break
            now, state = stop, [float(v) for v in solved.y[:, -1]]
        found._reached = reached
        if times:
            # Never report a precision finer than the solver was allowed near zero.
            peaks = numpy.abs(self.start)
            for table in values:
                peaks = numpy.maximum(peaks, numpy.max(numpy.abs(table), axis=1))
            found.nothing = numpy.maximum(allowed, relative * NOTHING * peaks).tolist()
            emptied = _first_overdraw(method, times, found._pieces, found.nothing)
            if emptied is not None:
                when, row = emptied
                key = list(self.index)[row]
                found._reached = when
                # A later failure (for instance, at the next choice) is beyond this run.
                found.findings = [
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
                ]
                return found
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


def _first_overdraw(
    method: str, times: Sequence[Any], pieces: Sequence[tuple[float, float, Any, Any]], floors: list[float]
) -> tuple[float, int] | None:
    """First passage below the rounding floor, including dips between solver nodes.

    The dense interpolants are polynomials of bounded degree on each accepted
    step. In the Bernstein basis their values lie between the smallest and
    largest coefficients. This usually rules out every stock in one array
    operation. Only possible crossings need a search through stationary points.
    """
    import numpy as np

    # Radau's cubic, BDF through order five, LSODA's Adams/BDF through order twelve.
    degree = {"Radau": 3, "BDF": 5, "LSODA": 12}[method]
    nodes = (1 - np.cos(np.linspace(0, np.pi, degree + 1))) / 2
    basis = np.array([
        math.comb(degree, k) * nodes**k * (1 - nodes)**(degree - k)
        for k in range(degree + 1)
    ])
    to_bernstein = np.linalg.inv(basis)
    # Bound temporary arrays independently of the number of integration steps.
    batch = max(1, 131072 // (len(floors) * (degree + 1)))
    lower = -np.asarray(floors)[:, None, None]
    for grid, (_, _, dense, _) in zip(times, pieces):
        for start in range(0, len(grid) - 1, batch):
            ends = grid[start : start + batch + 1]
            points = ends[:-1, None] + np.diff(ends)[:, None] * nodes
            points[:, -1] = ends[1:]
            samples = dense(points.ravel()).reshape(len(floors), -1, degree + 1)
            possible = np.any(samples @ to_bernstein < lower, axis=2)
            for step in np.flatnonzero(possible.any(axis=0)):
                left, right = float(ends[step]), float(ends[step + 1])
                crossings: list[tuple[float, int]] = []
                for row in np.flatnonzero(possible[:, step]):
                    # Between successive extrema the interpolant is monotone.
                    curve = np.polynomial.Chebyshev.fit(nodes, samples[row, step], degree, domain=[0, 1])
                    roots: list[complex] = curve.deriv().roots().tolist()
                    turns = sorted(float(x.real) for x in roots if x.imag == 0 and 0 < x.real < 1)
                    low = left
                    for x in [*turns, 1.0]:
                        high = right if x == 1.0 else left + (right - left) * x
                        if dense(high)[row] >= -floors[row]:
                            low = high
                            continue
                        # Confirm and locate the first crossing on the solver's own curve.
                        for _ in range(60):
                            mid = low + (high - low) / 2
                            if mid == low or mid == high:
                                break
                            if dense(mid)[row] < -floors[row]:
                                high = mid
                            else:
                                low = mid
                        crossings.append((low, int(row)))
                        break
                if crossings:
                    return min(crossings)
    return None


def integrate(
    run: Run,
    until: Quantity | None = None,
    *,
    method: str = "Radau",
    choose_every: Quantity | None = None,
) -> Trajectory:
    """Run a description that is plain kinetics on the floating-point core."""
    return Kinetics(run).integrate(until, method=method, choose_every=choose_every)

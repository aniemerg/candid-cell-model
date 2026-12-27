"""Advance a run through time.

This module implements the interpretation proposed in chapters 18 and 21 of
*Writing a Cell Model*.

1. Advance continuous quantities together to the earliest relevant change,
   including a threshold reached between reports. Credit work up to it once.
2. Install external changes due there. Collect the actions that are due on a
   common state. Use a supplied joint rule for incompatible claims. If none was
   given, keep each admissible order as an alternative history and say what
   prevents a unique choice.
3. Commit compatible effects together. Check again at the same instant for
   newly enabled actions. Retire each spent opportunity. Report an endless
   chain of immediate actions.
4. Publish the settled state and the laws now in force.

Amounts are advanced exactly, with fractions, wherever every rate in force is
constant between two changes. Where a rate depends on an amount that is itself
changing, those amounts are integrated numerically and marked approximate.

A value that needs a decision nobody supplied is never invented. It becomes
unknown from that instant, and so does everything that depends on it.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field, replace
from fractions import Fraction
from itertools import product

from cellmodel import linear, numeric
from cellmodel.answers import Inconsistent, Unresolved
from cellmodel.description import (
    EXTERNAL,
    ConditionInfo,
    Coverage,
    Discrete,
    EitherOrder,
    EventDecl,
    ExtentDecl,
    FactKind,
    FlowDecl,
    Interrupt,
    Margin,
    Nothing,
    Priority,
    RelationDecl,
    StartValue,
    Unknown,
)
from cellmodel.model import (
    Diagnostic,
    ExecutionRefused,
    ExecutionUnavailable,
    Run,
    Severity,
    _order_matters,
    _show,
)
from cellmodel.units import Quantity, Unit

Values = dict[str, StartValue]
Rates = dict[str, Quantity | None]

SAME_INSTANT_LIMIT = 200
"""Passes of immediate actions at one instant before the engine stops and says so."""

BOUNDARY_LIMIT = 100_000
"""Changes in one run before the engine stops and says so."""

STEP_LIMIT = 200_000
"""Numerical steps in one stretch before the engine stops and says so."""

STALL_LIMIT = 40
"""Changes in a row, each closer than the run resolves, before the engine says they accumulate."""

FRACTION_LIMIT = 512
"""Bits in the denominator of a held rate before it is rounded to machine precision."""


@dataclass(frozen=True)
class Lost:
    """Why a value stopped being known, and from when."""

    since: Fraction
    reason: str
    needs: str = ""


@dataclass
class Wait:
    """Progress of one uninterrupted spell toward an event."""

    progress: Fraction = Fraction(0)
    counting: bool = False


@dataclass(frozen=True)
class Occurrence:
    """One event acted, or one wait was cancelled, at one instant."""

    time: Fraction
    event: str
    sets: tuple[tuple[str, Discrete], ...]
    exact: bool = True
    cancelled: bool = False


@dataclass(frozen=True)
class Mode:
    """The laws in force between two changes."""

    balances: tuple[str, ...]
    retired: frozenset[str]
    held: Mapping[str, Quantity | None] | None = None


@dataclass
class Segment:
    """One stretch between two changes. Nothing is decided inside it."""

    t0: Fraction
    t1: Fraction
    start: Values
    slope: dict[str, Fraction]
    mode: Mode
    rates: Rates
    numeric: tuple[str, ...] = ()
    steps: list[tuple[Fraction, dict[str, Fraction]]] = field(default_factory=list)


@dataclass
class Branch:
    """One history being advanced."""

    time: Fraction
    values: Values
    waits: dict[str, Wait]
    lost: dict[str, Lost] = field(default_factory=dict)
    gaps: dict[str, list[tuple[Fraction, Fraction, Lost]]] = field(default_factory=dict)
    approx: dict[str, Fraction] = field(default_factory=dict)
    spent: set[str] = field(default_factory=set)
    armed: dict[str, bool] = field(default_factory=dict)
    retired: set[str] = field(default_factory=set)
    blocked: dict[str, Lost] = field(default_factory=dict)
    held: dict[str, Quantity | None] | None = None
    log: list[Occurrence] = field(default_factory=list)
    segments: list[Segment] = field(default_factory=list)
    choices: tuple[str, ...] = ()
    findings: list[Diagnostic] = field(default_factory=list)
    inexact_since: Fraction | None = None
    """The first instant that was located numerically. Every later time is approximate."""
    boundaries: int = 0
    stalls: int = 0
    crossed: tuple[str, ...] = ()
    """Whose comparison changed at the last located boundary."""
    stopped: bool = False
    opening: Values = field(default_factory=dict)

    def copy(self) -> Branch:
        return replace(
            self,
            values=dict(self.values),
            waits={k: replace(w) for k, w in self.waits.items()},
            lost=dict(self.lost),
            gaps={k: list(v) for k, v in self.gaps.items()},
            approx=dict(self.approx),
            spent=set(self.spent),
            armed=dict(self.armed),
            retired=set(self.retired),
            blocked=dict(self.blocked),
            held=None if self.held is None else dict(self.held),
            log=list(self.log),
            segments=list(self.segments),
            findings=list(self.findings),
        )

    @property
    def inexact_time(self) -> bool:
        return self.inexact_since is not None

    def report(self, finding: Diagnostic) -> None:
        if not any((f.code, f.where) == (finding.code, finding.where) for f in self.findings):
            self.findings.append(finding)


@dataclass(frozen=True)
class Entered:
    """What holds just after an instant: the laws in force and every rate they give."""

    mode: Mode
    snapshot: Values
    rates: Rates
    slope: dict[str, Fraction]
    numeric: tuple[str, ...]


@dataclass(frozen=True)
class _Tracked:
    """A comparison the engine follows, and whether it matters while rates are held."""

    owner: str
    margin: Margin
    of_rate: bool


class _Trouble(Exception):
    """A numerical stretch met a value it cannot evaluate."""


class Engine:
    """Everything about one run that does not change as time advances."""

    def __init__(self, run: Run) -> None:
        self.run = run
        self.model = model = run.model
        if run.until is None:
            raise ExecutionUnavailable(
                f"Run {run.label!r} has no clock. Give it until=, or ask its relations with solve()."
            )
        if run.interpretation.settlement != "immediate":
            raise ExecutionUnavailable(
                f"Only immediate settlement is implemented, not {run.interpretation.settlement!r}."
            )
        self.time: Unit = run.until.unit
        self.facts = model.facts()
        self.events: list[EventDecl] = sorted(model.events().values(), key=lambda e: e.key)
        self.governed: dict[str, FlowDecl | ExtentDecl] = dict(sorted(model._governed().items()))
        relations = model.relations()
        self.laws: dict[str, RelationDecl] = {
            k: r for k, r in sorted(relations.items()) if r.kind == "law"
        }
        self.balances: dict[str, RelationDecl] = {
            k: r for k, r in sorted(relations.items()) if r.kind == "balance"
        }
        self.derives = model.derives()
        self.signals = model.signals()
        self.controls: dict[str, list[str]] = {}
        for control in model.controls().values():
            self.controls.setdefault(control.target, []).append(control.key)
        self.shares: dict[str, list[str]] = {}
        for share in model.shares().values():
            self.shares.setdefault(share.stock, []).append(share.key)
        self.supplied = {
            key for key in self.facts if model.coverage(key) is Coverage.ENDPOINT
        }
        self.parameters: Values = {k: run.parameter(k) for k in model.parameters()}
        with_law = {law.of for law in self.laws.values()}
        self.recovered: list[str] = sorted(
            key
            for key, fact in self.facts.items()
            if fact.kind is FactKind.UNKNOWN and key not in with_law
        )
        mentioned = {read for b in self.balances.values() for read in b.reads}
        self.constants: Values = {
            key: start
            for key in self.recovered
            if key not in mentioned and (start := self.facts[key].start) is not None
        }
        self.free = [
            linear.Free(key, unit, self.facts[key].low, self.facts[key].high)
            for key in self.recovered
            if key in mentioned and (unit := self.facts[key].unit) is not None
        ]

        # What each unit of accepted work changes: facts first, then the record that counts it.
        self.effects: dict[str, list[tuple[str, Fraction]]] = {}
        self.record_units: dict[str, Unit] = {}
        for key, declared in self.governed.items():
            unit = declared.rate.unit * self.time
            if isinstance(declared, FlowDecl):
                ends = [(declared.source, Fraction(-1)), (declared.target, Fraction(1))]
                record = f"{key}.total"
            else:
                ends = [(c.fact, c.per_unit) for c in declared.changes]
                record = f"{key}.extent"
            kept = [(fact, per) for fact, per in ends if not fact.startswith(EXTERNAL)]
            self.effects[key] = [*kept, (record, Fraction(1))]
            self.record_units[record] = unit
        for key, law in self.laws.items():
            assert law.of is not None
            record = f"{key}.accrued"
            self.effects[key] = [(law.of, Fraction(1)), (record, Fraction(1))]
            self.record_units[record] = law.unit * self.time

        self.claimants: dict[str, list[str]] = {}
        for key, changes in self.effects.items():
            if key in self.laws:
                continue
            for fact, per in changes:
                if per < 0 and fact in self.facts:
                    self.claimants.setdefault(fact, []).append(key)
        self.drawn = sorted(
            fact
            for fact in self.claimants
            if self.facts[fact].kind in (FactKind.AMOUNT, FactKind.COUNT)
        )
        self.depends = {key: self._depends(key) for key in self.effects}
        self.tracked = self._tracked()

        self.grid: Fraction | None = None
        self.numerical_grid = False
        reading = run.interpretation
        if reading.sense_every is not None:
            self.grid = self._duration(reading.sense_every, "the sensing interval")
        elif reading.step is not None:
            self.grid = self._duration(reading.step, "the numerical step")
            self.numerical_grid = True
        if self.grid is not None and self.grid <= 0:
            raise ValueError("A sensing interval or a numerical step must be longer than zero.")
        self.relative = float(reading.tolerance)
        self.absolute = self.relative * 1e-3
        self.rounded = False

    # ----- preparation -----------------------------------------------------

    def _duration(self, quantity: Quantity, what: str) -> Fraction:
        if quantity.unit != self.time:
            raise ExecutionRefused(
                self.run.label,
                (
                    Diagnostic(
                        "time-unit",
                        Severity.ERROR,
                        (what,),
                        f"How long is {what} on this run's clock?",
                        f"It is {quantity}. The run is timed in {self.time}, "
                        "and no conversion between units of time is declared.",
                        f"A duration in {self.time}.",
                    ),
                ),
            )
        return quantity.value

    def _depends(self, key: str) -> frozenset[str]:
        """Facts whose amount enters the rate of ``key``, directly or through a control or a share."""

        def own(governed: str) -> set[str]:
            reads = set(self.governed[governed].rate.value_reads)
            for control in self.controls.get(governed, []):
                reads.update(self.model.controls()[control].rate.value_reads)
            return reads

        if key in self.laws:
            return frozenset(self.laws[key].reads)
        reads = own(key)
        for stock, claimants in self.claimants.items():
            if key in claimants and stock in self.shares:
                for other in claimants:
                    reads.update(own(other))
                for share in self.shares[stock]:
                    reads.update(self.model.shares()[share].capacity.value_reads)
        return frozenset(reads)

    def _tracked(self) -> list[_Tracked]:
        found: list[_Tracked] = []

        def add(owner: str, margins: Iterable[Margin], of_rate: bool) -> None:
            found.extend(_Tracked(owner, m, of_rate) for m in margins if m.value is not None)

        for event in self.events:
            add(event.key, event.condition.margins, False)
        for key, declared in self.governed.items():
            add(key, declared.rate.margins, True)
        for control in self.model.controls().values():
            add(control.key, control.rate.margins, True)
        for share in self.model.shares().values():
            add(share.key, share.capacity.margins, True)
        for key, law in self.laws.items():
            add(key, law.margins, True)
            if law.until is not None:
                add(key, law.until.margins, False)
        for key, relation in self.balances.items():
            if relation.during is not None:
                add(key, relation.during.margins, False)
        for stock in self.drawn:

            def amount(snapshot: Mapping[str, StartValue], stock: str = stock) -> Quantity | None:
                value = snapshot.get(stock)
                return value if isinstance(value, Quantity) else None

            found.append(_Tracked(stock, Margin(f"{stock} >= 0", ">=", (stock,), amount), False))
        return found

    def refusals(self) -> tuple[Diagnostic, ...]:
        """Findings that make the description itself unusable. A question that fails is not one."""
        found = [
            d
            for d in self.run.check()
            if d.severity is Severity.ERROR
            and not (d.code == "unbound-name" and d.question.startswith("What does the observation"))
        ]
        for key, declared in self.governed.items():
            for fact, _ in self.effects[key]:
                unit = self.facts[fact].unit if fact in self.facts else None
                if unit is not None and unit != declared.rate.unit * self.time:
                    found.append(self._wrong_clock(key, declared.rate.unit, fact, unit))
        for key, law in self.laws.items():
            assert law.of is not None
            unit = self.facts[law.of].unit if law.of in self.facts else None
            if unit is not None and unit != law.unit * self.time:
                found.append(self._wrong_clock(key, law.unit, law.of, unit))
        for key, signal in self.signals.items():
            for at, _ in signal.steps:
                if at.unit != self.time:
                    found.append(
                        Diagnostic(
                            "time-unit",
                            Severity.ERROR,
                            (key,),
                            f"When does {key} change on this run's clock?",
                            f"It changes at {at}. The run is timed in {self.time}.",
                            f"A time in {self.time}.",
                        )
                    )
        for event in self.events:
            if event.wait is not None and event.wait.duration.unit != self.time:
                found.append(
                    Diagnostic(
                        "time-unit",
                        Severity.ERROR,
                        (event.key,),
                        f"How long does {event.key} wait on this run's clock?",
                        f"It waits {event.wait.duration}. The run is timed in {self.time}.",
                        f"A duration in {self.time}.",
                    )
                )
        return tuple(found)

    def _wrong_clock(self, key: str, rate: Unit, fact: str, unit: Unit) -> Diagnostic:
        return Diagnostic(
            "time-unit",
            Severity.ERROR,
            (key, fact),
            f"How much does {key} change {fact} in one {self.time}?",
            f"Its rate is in {rate} and {fact} is in {unit}. The run is timed in {self.time}, "
            "and no conversion between units of time is declared.",
            f"A rate in {unit / self.time}, or a run timed in the rate's own unit of time.",
        )

    def quantity(self, time: Fraction) -> Quantity:
        return Quantity(time, self.time)

    def method_text(self) -> str:
        """How an approximate answer was approximated."""
        reading = self.run.interpretation
        if self.numerical_grid:
            return f"every rate held over numerical steps of {reading.step}"
        if self.grid is not None:
            # Rates are held between sensing instants, so nothing is integrated numerically.
            return "held rates rounded to sixteen digits once their exact fractions grew too long"
        return f"numerical integration to a relative tolerance of {float(reading.tolerance):g}"

    def reading_text(self) -> str:
        """How this run reads time, in one line."""
        reading = self.run.interpretation
        if reading.sense_every is not None:
            response = f"rates sensed every {reading.sense_every} and held between"
        else:
            response = "continuous response"
        method = (
            f", approximated by holding rates over steps of {reading.step}"
            if self.numerical_grid
            else ""
        )
        return f"{response}{method}, {reading.settlement} settlement, {reading.report} reported"

    # ----- the opening -------------------------------------------------------

    def open(self) -> Branch:
        """The supplied state just before time starts. Nothing has acted yet."""
        run = self.run
        supplied = run.state()
        values: Values = {}
        lost: dict[str, Lost] = {}
        zero = Fraction(0)
        for key, fact in self.facts.items():
            if key in self.recovered:
                continue
            value = supplied.get(key)
            if key in self.supplied:
                times = ", ".join(str(s.at) for s in self.model.supplies() if s.fact == key)
                lost[key] = Lost(
                    zero,
                    f"{key} is supplied only at {times}, with no path between.",
                    f"A trajectory for {key}.",
                )
            elif isinstance(value, Unknown):
                lost[key] = Lost(zero, f"{key} is unknown at the start: {value.reason}", value.needs)
            elif value is None:
                lost[key] = Lost(
                    zero,
                    f"{key} has no starting value and no balance determines it.",
                    "A starting value.",
                )
            else:
                values[key] = value
        for record, unit in self.record_units.items():
            values[record] = Quantity(zero, unit)
        branch = Branch(zero, values, {e.key: Wait() for e in self.events if e.wait}, lost=lost)
        for finding in run.check():
            if finding.code == "depends-on-unknown":
                branch.report(replace(finding, at=self.quantity(zero)))
        snapshot = self.snapshot(values, self._mode(branch, values))
        for event in self.events:
            if event.wait is None:
                continue
            given = run.elapsed.get(event.key)
            if given is not None:
                branch.waits[event.key].progress = self._duration(given, "a wait")
            elif (
                not run.waits_start_at_zero
                and event.condition.holds is not None
                and event.condition.holds(snapshot) is True
            ):
                self._lose_event(
                    branch,
                    event,
                    "missing-history",
                    f"When does {event.key} complete?",
                    f"Its condition ({event.condition.text}) already holds at the start, and no "
                    "elapsed time was supplied. A missing age is not zero.",
                    f"The time already spent, up to {event.wait.duration}, "
                    "or a statement that waits start at zero.",
                )
        branch.opening = dict(values)
        if self.numerical_grid:
            branch.inexact_since = zero
        return branch

    # ----- evaluating one state -------------------------------------------------

    def _mode(self, branch: Branch, values: Mapping[str, StartValue]) -> Mode:
        """Which balances apply and which laws have ended, judged on one state."""
        base = {**self.constants, **self.parameters, **values}
        active: list[str] = []
        for key, relation in self.balances.items():
            if relation.during is None or relation.during.holds is None:
                active.append(key)
            elif relation.during.holds(base) is True:
                active.append(key)
        mode = Mode(tuple(active), frozenset(branch.retired), branch.held)
        ended = set(branch.retired)
        if any(law.until is not None for law in self.laws.values()):
            snapshot = self.snapshot(values, mode)
            for key, law in self.laws.items():
                if law.until is not None and law.until.holds is not None:
                    if law.until.holds(snapshot) is True:
                        ended.add(key)
        return Mode(tuple(active), frozenset(ended), branch.held)

    def snapshot(
        self,
        values: Mapping[str, StartValue],
        mode: Mode,
        trouble: list[Inconsistent | Unresolved] | None = None,
    ) -> Values:
        """Everything a declared law may read in one state.

        An unknown with no law of its own is recovered from the balances in
        force. One the balances leave free is absent, so whatever reads it is
        unknown too.
        """
        snapshot: Values = {**self.constants, **self.parameters, **values}
        if not self.free:
            return snapshot

        def probing(relation: RelationDecl) -> linear.Probe:
            assert relation.value is not None
            evaluate = relation.value
            return lambda unknowns: evaluate({**snapshot, **unknowns})

        balances = {k: probing(self.balances[k]) for k in mode.balances}
        found = linear.determined(balances, self.free)
        if isinstance(found, dict):
            snapshot.update(found)
        elif trouble is not None:
            trouble.append(found)
        return snapshot

    def _request(self, key: str, snapshot: Values, branch: Branch | None) -> Quantity | None:
        declared = self.governed[key]
        if declared.rate.value is None:
            return None
        baseline = declared.rate.value(snapshot)
        controls = self.controls.get(key, [])
        if not controls or baseline is None:
            return baseline
        if len(controls) > 1:
            if branch is not None:
                branch.report(
                    Diagnostic(
                        "unsettled-control",
                        Severity.OPEN,
                        (key, *sorted(controls)),
                        f"Which replacement of the rate of {key} applies?",
                        f"{' and '.join(sorted(controls))} each replace its effective rate.",
                        "An order in which they apply, or one common function.",
                        at=self.quantity(branch.time),
                    )
                )
            return None
        replacement = self.model.controls()[controls[0]].rate.value
        assert replacement is not None
        return replacement({**snapshot, f"{key}.baseline": baseline})

    def rates(self, snapshot: Values, mode: Mode, branch: Branch | None = None) -> Rates:
        """The granted rate of every flow and cycle, and the rate of every law in force."""
        blocked = branch.blocked if branch is not None else {}
        if mode.held is not None:
            return {
                key: None if key in blocked else rate
                for key, rate in mode.held.items()
                if key not in mode.retired
            }
        granted: Rates = {key: self._request(key, snapshot, branch) for key in self.governed}
        limited: set[str] = set()
        for stock, claimants in self.claimants.items():
            policies = self.shares.get(stock, [])
            requests = {c: granted[c] for c in claimants}
            if not policies:
                asking = [c for c, r in requests.items() if r is None or r.value != 0]
                if len({c.split(".")[0] for c in asking}) > 1:
                    for c in asking:
                        granted[c] = None
                    if branch is not None:
                        branch.report(self._unshared(stock, sorted(asking), branch.time))
                continue
            share = self.model.shares()[policies[0]]
            capacity = share.capacity.value(snapshot) if share.capacity.value else None
            if len(policies) > 1 or capacity is None or any(r is None for r in requests.values()):
                for c in claimants:
                    granted[c] = None
                if len(policies) > 1 and branch is not None:
                    branch.report(
                        Diagnostic(
                            "several-policies",
                            Severity.OPEN,
                            (stock, *sorted(policies)),
                            f"Which policy shares {stock}?",
                            f"{' and '.join(sorted(policies))} each publish one.",
                            "One policy for the stock.",
                            at=self.quantity(branch.time),
                        )
                    )
                continue
            asked = {c: r for c, r in requests.items() if r is not None}
            total = sum((r.value for r in asked.values()), Fraction(0))
            shared: dict[str, Quantity] = {}
            if share.policy == "proportional":
                factor = min(Fraction(1), capacity.value / total) if total else Fraction(0)
                shared = {c: r * factor for c, r in asked.items()}
            else:
                left = capacity
                for c in share.order:
                    if c in asked:
                        shared[c] = min(asked[c], left)
                        left = left - shared[c]
                # Claimants the policy does not rank come after those it does. Among
                # themselves they have no order, so a shortfall between them is not decided.
                unranked = sorted(set(asked) - set(share.order))
                wanting = [c for c in unranked if asked[c].value != 0]
                wanted = sum((asked[c].value for c in unranked), Fraction(0))
                if wanted <= left.value:
                    shared.update({c: asked[c] for c in unranked})
                elif len(wanting) == 1:
                    shared.update({c: min(asked[c], left) for c in unranked})
                else:
                    for c in wanting:
                        granted[c] = None
                    shared.update({c: asked[c] for c in unranked if c not in wanting})
                    if branch is not None:
                        branch.report(
                            Diagnostic(
                                "unranked-claimants",
                                Severity.OPEN,
                                (stock, policies[0], *wanting),
                                f"How is what remains of {stock} divided between "
                                f"{' and '.join(wanting)}?",
                                f"{policies[0]} ranks {', '.join(share.order) or 'nobody'} first and "
                                "says nothing about the others. Together they request more than remains.",
                                "A place in the order for each, or a rule for those the order leaves out.",
                                at=self.quantity(branch.time),
                            )
                        )
            for c, rate in shared.items():
                previous = granted[c]
                granted[c] = (
                    min(previous, rate) if c in limited and previous is not None else rate
                )
                limited.add(c)
        for key, law in self.laws.items():
            if key in mode.retired:
                continue
            granted[key] = law.value(snapshot) if law.value is not None else None
        for key in blocked:
            granted[key] = None
        return granted

    def _unshared(self, stock: str, claimants: list[str], time: Fraction) -> Diagnostic:
        return Diagnostic(
            "unshared-stock",
            Severity.OPEN,
            (stock, *claimants),
            f"How is {stock} divided when {' and '.join(claimants)} draw on it together?",
            "Each requests material from it, and no owner publishes a policy. "
            "That the stock cannot go negative leaves the split open.",
            "A sharing policy published for the stock.",
            at=self.quantity(time),
        )

    def slopes(self, rates: Rates) -> tuple[dict[str, Fraction], dict[str, str]]:
        """How fast each amount and record changes, and which cannot be said and why."""
        slope: dict[str, Fraction] = {}
        unknown: dict[str, str] = {}
        for key, changes in self.effects.items():
            if key not in rates:
                continue
            rate = rates[key]
            for target, per in changes:
                if rate is None:
                    unknown.setdefault(target, key)
                elif rate.value:
                    slope[target] = slope.get(target, Fraction(0)) + per * rate.value
        return slope, unknown

    # ----- losing what cannot be known ------------------------------------------

    def lose(self, branch: Branch, key: str, reason: str, needs: str = "") -> bool:
        if key in branch.lost or key in self.recovered:
            return False
        branch.values.pop(key, None)
        branch.lost[key] = Lost(branch.time, reason, needs)
        return True

    def _lose_event(
        self, branch: Branch, event: EventDecl, code: str, question: str, because: str, needed: str
    ) -> None:
        changed = False
        for assignment in event.sets:
            changed |= self.lose(
                branch,
                assignment.fact,
                f"Whether and when {event.key} acts is not known. {because}",
                needed,
            )
        changed |= self.lose(
            branch, f"{event.key}.history", f"Whether and when {event.key} acts is not known.", needed
        )
        branch.spent.add(event.key)
        if changed or code == "missing-history":
            branch.report(
                Diagnostic(
                    code,
                    Severity.OPEN,
                    (event.key,),
                    question,
                    because,
                    needed,
                    tuple(
                        key
                        for key in self.model.unaffected_by(a.fact for a in event.sets)
                        if key not in branch.lost
                    ),
                    at=self.quantity(branch.time),
                )
            )

    def _undecided(self, branch: Branch, event: EventDecl) -> None:
        missing = sorted(r for r in event.condition.reads if r in branch.lost)
        because = (
            f"Its condition reads {', '.join(missing)}. " + branch.lost[missing[0]].reason
            if missing
            else "Its condition reads a value that no balance determines."
        )
        self._lose_event(
            branch,
            event,
            "depends-on-unknown",
            f"Does {event.key} act?",
            because,
            branch.lost[missing[0]].needs if missing else "The missing value.",
        )

    # ----- what holds just after an instant ---------------------------------------

    def epsilon(self, until: Fraction) -> Fraction:
        """A stretch far shorter than any the run resolves. It is used to look just past an instant."""
        return (until if until > 0 else Fraction(1)) / 2**64

    def enter(self, branch: Branch, until: Fraction) -> Entered:
        """Find the laws in force just after this instant, and every rate they give.

        A comparison that sits exactly on its boundary is judged by where the
        amounts are heading. ``supply > 0`` is false at an empty stock, and
        true an instant later if material is arriving. The rates and the
        direction of travel must agree with each other. If they cannot, the
        boundary has no consistent continuation and the engine says so.
        """
        eps = self.epsilon(until)
        while True:
            heading: dict[str, Fraction] = {}
            signatures: list[tuple[object, ...]] = []
            previous_slope: dict[str, Fraction] | None = None
            disagreeing: tuple[Mapping[str, Fraction], Mapping[str, Fraction]] = ({}, {})
            lost_something = False
            entered: Entered | None = None
            for attempt in range(12):
                probe = _shifted(branch.values, heading, eps) if attempt else branch.values
                mode = self._mode(branch, probe)
                if not attempt:
                    # A law whose stopping condition holds at this instant has ended for good,
                    # even if what it compared with moves on.
                    branch.retired |= mode.retired
                trouble: list[Inconsistent | Unresolved] = []
                snapshot = self.snapshot(probe, mode, trouble)
                for found in trouble:
                    self._report_balances(branch, found)
                rates = self.rates(snapshot, mode, branch)
                slope, unknown = self.slopes(rates)
                for target, source in unknown.items():
                    lost_something |= self._lose_target(branch, target, source)
                if lost_something:
                    break
                slope = {k: v for k, v in slope.items() if k in branch.values}
                signature = self._signature(snapshot, mode)
                numeric_keys = tuple(k for k in self._varying(slope, mode) if k in branch.values)
                agrees = attempt > 0 and signature == signatures[-1]
                if agrees and (numeric_keys or slope == previous_slope):
                    entered = Entered(mode, snapshot, rates, slope, numeric_keys)
                    break
                if signature in signatures[:-1] or (agrees and attempt > 8):
                    disagreeing = (previous_slope or {}, slope)
                    break
                signatures.append(signature)
                previous_slope = slope
                heading = slope
            if lost_something:
                continue
            if entered is None:
                self._no_continuation(branch, *disagreeing)
                continue
            for stock in self.drawn:
                value = branch.values.get(stock)
                if not isinstance(value, Quantity) or entered.slope.get(stock, 0) >= 0:
                    continue
                if value.value <= 0:
                    if self._overdrawn(branch, stock):
                        lost_something = True
            if lost_something:
                continue
            branch.retired |= entered.mode.retired
            return entered

    def _signature(self, snapshot: Values, mode: Mode) -> tuple[object, ...]:
        signs: list[object] = [mode.balances, mode.retired]
        for tracked in self.tracked:
            assert tracked.margin.value is not None
            value = tracked.margin.value(snapshot)
            signs.append(None if value is None else (value.value > 0) - (value.value < 0))
        return tuple(signs)

    def _varying(self, slope: Mapping[str, Fraction], mode: Mode) -> tuple[str, ...]:
        """Amounts fed by a rate that reads an amount that is itself changing."""
        if mode.held is not None:
            return ()
        moving = {k for k, v in slope.items() if v != 0}
        through_balances: set[str] = set()
        for key in mode.balances:
            through_balances.update(self.balances[key].reads)
        through_balances -= set(self.recovered)
        varying: set[str] = set()
        grew = True
        while grew:
            grew = False
            for key, reads in self.depends.items():
                if key in varying or key in mode.retired:
                    continue
                expanded = set(reads)
                if expanded.intersection(self.recovered):
                    expanded |= through_balances
                if expanded & moving:
                    varying.add(key)
                    moving.update(target for target, _ in self.effects[key])
                    grew = True
        return tuple(sorted({target for key in varying for target, _ in self.effects[key]}))

    def _lose_target(self, branch: Branch, target: str, source: str) -> bool:
        blocked = branch.blocked.get(source)
        if blocked is not None:
            return self.lose(branch, target, blocked.reason, blocked.needs)
        declared = self.governed.get(source)
        reads = declared.rate.reads if declared is not None else self.laws[source].reads
        missing = sorted(r for r in reads if r in branch.lost)
        asked = [f for f in branch.findings if source in f.where]
        if asked:
            why, needs = f"{asked[0].question} {asked[0].because}", asked[0].needed
        elif missing:
            why = f"The rate of {source} reads {', '.join(missing)}. {branch.lost[missing[0]].reason}"
            needs = branch.lost[missing[0]].needs
        else:
            why = f"The rate of {source} cannot be evaluated in this state."
            needs = "A rate defined in this state."
        return self.lose(branch, target, why, needs)

    def _report_balances(self, branch: Branch, found: Inconsistent | Unresolved) -> None:
        if isinstance(found, Inconsistent):
            branch.report(
                Diagnostic(
                    "conflicting-balances",
                    Severity.OPEN,
                    found.declarations,
                    "Can every balance hold in this state?",
                    "No. No values of the unknowns satisfy all of them.",
                    "A withdrawn relation, or a condition that limits when one applies.",
                    at=self.quantity(branch.time),
                )
            )
        else:
            branch.report(
                Diagnostic(
                    "unresolved-balances",
                    Severity.OPEN,
                    tuple(self.balances),
                    "What do the balances give for the unknowns?",
                    found.tried,
                    "Relations that are linear in the unknowns, or a solver for these.",
                    at=self.quantity(branch.time),
                )
            )

    def _no_continuation(
        self, branch: Branch, one: Mapping[str, Fraction], other: Mapping[str, Fraction]
    ) -> None:
        differing = sorted(
            k for k in {*one, *other} if one.get(k, 0) != other.get(k, 0) and k in branch.values
        )
        sources = sorted(
            key
            for key, changes in self.effects.items()
            if any(target in differing for target, _ in changes)
        )
        because = (
            f"At this instant the rates of {', '.join(sources) or 'the laws'} switch each time the "
            "amounts start to move. Each choice of rates contradicts the direction it produces."
        )
        needed = "A rule for the boundary itself, such as a rate that balances there."
        branch.report(
            Diagnostic(
                "no-continuation",
                Severity.OPEN,
                tuple(sources),
                f"How do {', '.join(differing) or 'the amounts'} continue from this instant?",
                because,
                needed,
                at=self.quantity(branch.time),
            )
        )
        for source in sources:
            branch.blocked[source] = Lost(branch.time, because, needed)
        if not sources:
            branch.stopped = True
            for key in list(branch.values):
                if key in self.facts or key in self.record_units:
                    self.lose(branch, key, because, needed)

    def _overdrawn(self, branch: Branch, stock: str) -> bool:
        claimants = sorted(self.claimants[stock])
        because = (
            f"{stock} is empty and {' and '.join(claimants)} still "
            f"{'requests' if len(claimants) == 1 else 'request'} material from it. "
            "No rate states a rule for an empty source."
        )
        needed = (
            f"A condition on the rate, such as when({stock} > 0, ...), or a rule the owner of "
            f"{stock} publishes."
        )
        branch.report(
            Diagnostic(
                "overdrawn-stock",
                Severity.OPEN,
                (stock, *claimants),
                f"What do {' and '.join(claimants)} do when {stock} is empty?",
                because,
                needed,
                at=self.quantity(branch.time),
            )
        )
        changed = False
        for claimant in claimants:
            if claimant not in branch.blocked:
                branch.blocked[claimant] = Lost(branch.time, because, needed)
                changed = True
        return changed

    # ----- settling one instant ---------------------------------------------------

    def install(self, branch: Branch) -> None:
        """Install supplied inputs due now. A signal's new value applies from its stated time."""
        for key, signal in self.signals.items():
            for at, value in signal.steps:
                if self._duration(at, "a signal change") == branch.time:
                    branch.values[key] = value

    def settle(self, branch: Branch, until: Fraction) -> list[tuple[Branch, Entered | None]]:
        self.install(branch)
        return self._settle(branch, until, frozenset(), 0)

    def _settle(
        self, branch: Branch, until: Fraction, forced: frozenset[str], passes: int
    ) -> list[tuple[Branch, Entered | None]]:
        seen: list[tuple[Values, frozenset[str], tuple[tuple[str, bool], ...]]] = []
        while True:
            passes += 1
            now = (dict(branch.values), frozenset(branch.spent), tuple(sorted(branch.armed.items())))
            if passes > SAME_INSTANT_LIMIT or now in seen:
                self._unsettled(branch, repeated=now in seen)
                return [(branch, None)]
            seen.append(now)
            snapshot = self.snapshot(branch.values, self._mode(branch, branch.values))
            due = self._due(branch, snapshot, forced)
            forced = frozenset()
            if not due:
                break
            alternatives = self._arrange(branch, due, snapshot)
            if len(alternatives) == 1:
                label, acting, finding = alternatives[0]
                if not acting:
                    self._unsettled(branch, repeated=False)
                    return [(branch, None)]
                self._apply(branch, acting)
                continue
            forks = [branch.copy() for _ in alternatives]
            settled: list[tuple[Branch, Entered | None]] = []
            for fork, (label, acting, finding) in zip(forks, alternatives):
                fork.choices = (*fork.choices, label)
                if finding is not None:
                    fork.report(finding)
                self._apply(fork, acting)
                settled += self._settle(fork, until, frozenset(), passes)
            self._agree(settled)
            return settled
        self.sense(branch)
        entered = self.enter(branch, until)
        while self._undecidable(branch, entered):
            entered = self.enter(branch, until)
        late = self._late(branch, entered)
        if late:
            return self._settle(branch, until, late, passes)
        self._count(branch, entered)
        return [(branch, entered)]

    def _due(self, branch: Branch, snapshot: Values, forced: frozenset[str]) -> list[EventDecl]:
        due: list[EventDecl] = []
        for event in self.events:
            if event.key in branch.spent or event.condition.holds is None:
                continue
            holds = event.condition.holds(snapshot)
            if holds is None:
                self._undecided(branch, event)
                continue
            armed = branch.armed.get(event.key, True)
            if not holds and not event.once:
                branch.armed[event.key] = True
            if event.wait is None:
                if (holds and armed) or event.key in forced:
                    due.append(event)
            elif holds and armed:
                needed = self._duration(event.wait.duration, "a wait")
                if branch.waits[event.key].progress >= needed:
                    due.append(event)
        return due

    def _arrange(
        self, branch: Branch, due: list[EventDecl], snapshot: Values
    ) -> list[tuple[str, list[EventDecl], Diagnostic | None]]:
        """Decide which due events act together now. Each alternative is one admissible order."""
        deferred: set[str] = set()
        open_pairs: list[tuple[EventDecl, EventDecl, Diagnostic | None]] = []
        for i, a in enumerate(due):
            for b in due[i + 1 :]:
                why = self._conflict(a, b, snapshot)
                if why is None:
                    continue
                rule = next((r for r in self.model.rules if r.covers(a.key, b.key)), None)
                if isinstance(rule, Priority):
                    deferred.add(rule.then)
                elif isinstance(rule, EitherOrder):
                    open_pairs.append((a, b, None))
                else:
                    reader, writer, because, where = why
                    open_pairs.append(
                        (
                            a,
                            b,
                            Diagnostic(
                                "unsettled-order",
                                Severity.OPEN,
                                where,
                                f"Does {reader} act when {writer} comes due at the same instant?",
                                because,
                                "A priority between the two events, or a statement that both "
                                "outcomes are kept.",
                                at=self.quantity(branch.time),
                            ),
                        )
                    )
        if not open_pairs:
            return [("", [e for e in due if e.key not in deferred], None)]
        alternatives: list[tuple[str, list[EventDecl], Diagnostic | None]] = []
        for picks in product((0, 1), repeat=len(open_pairs)):
            later = set(deferred)
            labels: list[str] = []
            finding: Diagnostic | None = None
            for pick, (a, b, diagnostic) in zip(picks, open_pairs):
                first, second = (a, b) if pick == 0 else (b, a)
                later.add(second.key)
                labels.append(f"{first.key} acts before {second.key}")
                finding = finding or diagnostic
            acting = [e for e in due if e.key not in later]
            if acting and not any(acting == other for _, other, _ in alternatives):
                alternatives.append(("; ".join(labels), acting, finding))
        return alternatives or [("", [], None)]

    def _conflict(
        self, a: EventDecl, b: EventDecl, snapshot: Values
    ) -> tuple[str, str, str, tuple[str, ...]] | None:
        """Why the order of two due events matters, if it does."""
        for reader, writer in ((a, b), (b, a)):
            assert reader.condition.holds is not None
            after = {**snapshot, **{s.fact: s.value for s in writer.sets}}
            if reader.condition.holds(snapshot) is not True:
                continue
            if reader.condition.holds(after) is False:
                for assignment in writer.sets:
                    if assignment.fact in reader.condition.reads:
                        why = _order_matters(reader, writer.key, assignment.fact, assignment.value)
                        if why is not None:
                            return reader.key, writer.key, why, (reader.key, writer.key, assignment.fact)
                return (
                    reader.key,
                    writer.key,
                    f"What {writer.key} sets makes the condition of {reader.key} false.",
                    (reader.key, writer.key),
                )
        mine = {s.fact: s.value for s in a.sets}
        for assignment in b.sets:
            if assignment.fact in mine and not _same(mine[assignment.fact], assignment.value):
                return (
                    a.key,
                    b.key,
                    f"{a.key} sets {assignment.fact} to {_show(mine[assignment.fact])}. "
                    f"{b.key} sets it to {_show(assignment.value)}.",
                    (a.key, b.key, assignment.fact),
                )
        return None

    def _apply(self, branch: Branch, acting: list[EventDecl]) -> None:
        """Apply the accepted effects together, once. Every other fact is left as it was."""
        for event in acting:
            for assignment in event.sets:
                branch.values[assignment.fact] = assignment.value
                was = branch.lost.pop(assignment.fact, None)
                if was is not None:
                    branch.gaps.setdefault(assignment.fact, []).append(
                        (was.since, branch.time, was)
                    )
            branch.log.append(
                Occurrence(
                    branch.time,
                    event.key,
                    tuple((s.fact, s.value) for s in event.sets),
                    exact=not branch.inexact_time,
                )
            )
            if event.once:
                branch.spent.add(event.key)
            else:
                branch.armed[event.key] = False
            if event.wait is not None:
                branch.waits[event.key] = Wait()

    def _agree(self, settled: list[tuple[Branch, Entered | None]]) -> None:
        """Say what every alternative at this instant still agrees on."""
        branches = [branch for branch, _ in settled]
        if not branches:
            return
        first = branches[0]
        common = sorted(
            key
            for key in self.facts
            if key in first.values
            and all(key in b.values and _same(b.values[key], first.values[key]) for b in branches)
        )
        known = tuple(f"{key} = {_show(first.values[key])}" for key in common)
        now = self.quantity(branches[0].time)
        for branch in branches:
            branch.findings = [
                replace(f, still_known=known)
                if f.code == "unsettled-order" and f.at == now and not f.still_known
                else f
                for f in branch.findings
            ]

    def _unsettled(self, branch: Branch, *, repeated: bool) -> None:
        events = sorted({o.event for o in branch.log if o.time == branch.time})
        because = (
            "The same state came back at this instant, so the chain of immediate actions never ends."
            if repeated
            else f"After {SAME_INSTANT_LIMIT} passes of immediate actions the state had not settled. "
            "That limit alone proves neither an endless chain nor a stable state."
        )
        needed = "What ends the chain: an opportunity that is spent, or a condition that stops holding."
        branch.report(
            Diagnostic(
                "no-stable-state" if repeated else "effort-limit",
                Severity.OPEN,
                tuple(events),
                "What is the settled state at this instant?",
                because,
                needed,
                at=self.quantity(branch.time),
            )
        )
        self._stop(branch, because, needed)

    def _stop(self, branch: Branch, because: str, needed: str) -> None:
        branch.stopped = True
        for key in [*self.facts, *self.record_units]:
            self.lose(branch, key, because, needed)

    def sense(self, branch: Branch) -> None:
        """Refresh held rates, if this instant is one at which the run senses."""
        if self.grid is None or (branch.time / self.grid).denominator != 1:
            return
        branch.held = None
        mode = self._mode(branch, branch.values)
        sensed = self.rates(self.snapshot(branch.values, mode), mode, branch)
        for key, rate in sensed.items():
            if rate is None:
                continue
            too_long = rate.value.denominator.bit_length() > FRACTION_LIMIT
            if self.numerical_grid or too_long:
                # A fixed numerical step is an approximation already. Elsewhere a fraction
                # that has grown past any use is rounded, and the result says so.
                sensed[key] = Quantity(Fraction(float(rate.value)), rate.unit)
                if too_long and not self.numerical_grid:
                    self.rounded = True
                    if branch.inexact_since is None:
                        branch.inexact_since = branch.time
        branch.held = sensed

    def _undecidable(self, branch: Branch, entered: Entered) -> bool:
        """Mark every event whose condition reads a value lost at this instant.

        Finding the rates in force can show that a value is not determined.
        An event that reads it is undecided from this same instant, and what
        the event sets is unknown from now on.
        """
        instant = self.snapshot(branch.values, entered.mode)
        found = False
        for event in self.events:
            if event.key in branch.spent or event.condition.holds is None:
                continue
            if event.condition.holds(instant) is None:
                self._undecided(branch, event)
                found = True
        return found

    def _late(self, branch: Branch, entered: Entered) -> frozenset[str]:
        """Events whose condition is false at this instant and true just after it.

        A strict comparison has no first instant at which it holds. Such an
        event acts at this instant, after everything else here has settled.
        """
        instant = self.snapshot(branch.values, entered.mode)
        late: set[str] = set()
        for event in self.events:
            if event.key in branch.spent or event.wait is not None:
                continue
            holds = event.condition.holds
            if holds is None or not branch.armed.get(event.key, True):
                continue
            if holds(instant) is False and holds(entered.snapshot) is True:
                late.add(event.key)
        return frozenset(late)

    def _count(self, branch: Branch, entered: Entered) -> None:
        """Start, continue or interrupt each wait, judged on the settled state."""
        for event in self.events:
            if event.wait is None or event.key in branch.spent:
                continue
            assert event.condition.holds is not None
            holds = event.condition.holds(entered.snapshot)
            wait = branch.waits[event.key]
            if holds is None:
                self._undecided(branch, event)
            elif holds and branch.armed.get(event.key, True):
                wait.counting = True
            else:
                if not holds and not event.once:
                    branch.armed[event.key] = True
                if wait.counting and event.wait.on_interrupt is Interrupt.CANCEL:
                    branch.spent.add(event.key)
                    branch.log.append(
                        Occurrence(
                            branch.time, event.key, (), exact=not branch.inexact_time, cancelled=True
                        )
                    )
                if event.wait.on_interrupt is not Interrupt.PAUSE:
                    wait.progress = Fraction(0)
                wait.counting = False

    # ----- between two changes -----------------------------------------------------

    def _scheduled(self, branch: Branch, until: Fraction) -> Fraction:
        """The earliest time already known: the horizon, an input, a sensing instant or a wait."""
        now = branch.time
        times = [until]
        for signal in self.signals.values():
            times += [at.value for at, _ in signal.steps if at.value > now]
        if self.grid is not None:
            times.append((now // self.grid + 1) * self.grid)
        for event in self.events:
            if event.wait is None or event.key in branch.spent:
                continue
            wait = branch.waits[event.key]
            if wait.counting:
                left = event.wait.duration.value - wait.progress
                if left > 0:
                    times.append(now + left)
        return min(t for t in times if t > now)

    def _margins(self, branch: Branch, mode: Mode) -> list[_Tracked]:
        held = mode.held is not None
        return [
            t
            for t in self.tracked
            if not (held and t.of_rate)
            and t.owner not in branch.spent
            and t.owner not in mode.retired
            and t.owner not in branch.lost
        ]

    def advance(self, branch: Branch, entered: Entered, until: Fraction) -> None:
        """Carry one history to its next change. Credit the work earned on the way once."""
        branch.boundaries += 1
        if branch.boundaries > BOUNDARY_LIMIT:
            because = (
                f"The run met {BOUNDARY_LIMIT} changes before {self.quantity(until)}. That limit "
                "alone does not prove that changes accumulate before the horizon."
            )
            branch.report(
                Diagnostic(
                    "effort-limit",
                    Severity.OPEN,
                    (),
                    "Does the run reach its horizon?",
                    because,
                    "A longer limit, or the rule that makes each change strictly later.",
                    at=self.quantity(branch.time),
                )
            )
            self._stop(branch, because, "A longer limit.")
            return
        scheduled = self._scheduled(branch, until)
        earlier = branch.time
        branch.crossed = ()
        if entered.numeric:
            self._integrate(branch, entered, scheduled, until)
        else:
            self._glide(branch, entered, scheduled, until)
        if branch.time - earlier < until / 10**9 and branch.time < until and branch.crossed:
            branch.stalls += 1
            if branch.stalls >= STALL_LIMIT:
                self._accumulating(branch)
        else:
            branch.stalls = 0

    def _accumulating(self, branch: Branch) -> None:
        """Changes keep arriving closer together than the run resolves. Say so and stop that part."""
        owners = branch.crossed
        sources: set[str] = set()
        for owner in owners:
            if owner in self.effects:
                sources.add(owner)
            elif owner in self.claimants:
                sources.update(self.claimants[owner])
            elif owner in self.model.controls():
                sources.add(self.model.controls()[owner].target)
            elif owner in self.model.shares():
                sources.update(self.claimants.get(self.model.shares()[owner].stock, []))
        because = (
            f"The comparisons of {', '.join(owners)} changed {STALL_LIMIT} times in a row, each "
            "sooner than the run resolves. Changes that accumulate at one instant have no settled "
            "continuation."
        )
        needed = "A rule for this boundary, such as a rate that balances there."
        branch.report(
            Diagnostic(
                "accumulating-changes",
                Severity.OPEN,
                tuple(sorted({*owners, *sources})),
                "How does the run continue past this instant?",
                because,
                needed,
                at=self.quantity(branch.time),
            )
        )
        branch.stalls = 0
        if not sources:
            self._stop(branch, because, needed)
        for source in sources:
            branch.blocked[source] = Lost(branch.time, because, needed)

    def _glide(self, branch: Branch, entered: Entered, scheduled: Fraction, until: Fraction) -> None:
        """Every rate in force is constant. Move exactly to the next change."""
        start = dict(branch.values)
        slope = entered.slope
        mode = entered.mode
        eps = self.epsilon(until)
        span = scheduled - branch.time
        exact = True

        def state(offset: Fraction) -> Values:
            return self.snapshot(_shifted(start, slope, offset), mode)

        roots: list[tuple[Fraction, str]] = []
        if slope:
            base = state(Fraction(0))
            one, two = state(eps), state(2 * eps)
            for tracked in self._margins(branch, mode):
                value = tracked.margin.value
                assert value is not None
                g0, g1, g2 = value(base), value(one), value(two)
                if g0 is None or g1 is None or g2 is None:
                    continue
                if g2.value - g1.value == g1.value - g0.value:
                    rise = (g1.value - g0.value) / eps
                    if rise != 0 and g0.value != 0 and -g0.value / rise > 0:
                        roots.append((-g0.value / rise, tracked.owner))
                        span = min(span, -g0.value / rise)
                    continue
                found = _first_crossing(lambda offset: value(state(offset)), span)
                if found is not None and found < span:
                    roots.append((found, tracked.owner))
                    span, exact = found, False
        branch.crossed = tuple(sorted({owner for root, owner in roots if root == span}))
        self._move(branch, entered, start, span, (), inexact_end=not exact)

    def _move(
        self,
        branch: Branch,
        entered: Entered,
        start: Values,
        span: Fraction,
        numeric_keys: tuple[str, ...],
        steps: list[tuple[Fraction, dict[str, Fraction]]] | None = None,
        *,
        inexact_end: bool = False,
    ) -> None:
        t0 = branch.time
        if inexact_end and branch.inexact_since is None:
            branch.inexact_since = t0 + span
        for key, rate in entered.slope.items():
            if key in numeric_keys or rate == 0:
                continue
            value = start[key]
            assert isinstance(value, Quantity)
            branch.values[key] = Quantity(value.value + rate * span, value.unit)
            if branch.inexact_time:
                branch.approx.setdefault(key, t0)  # its time, or a held rate, is approximate
        for key in numeric_keys:
            branch.approx.setdefault(key, t0)
        for wait in branch.waits.values():
            if wait.counting:
                wait.progress += span
        branch.segments.append(
            Segment(
                t0,
                t0 + span,
                start,
                {k: v for k, v in entered.slope.items() if k not in numeric_keys},
                entered.mode,
                entered.rates,
                numeric_keys,
                steps or [],
            )
        )
        branch.time = t0 + span

    # ----- a stretch that needs numerical integration ------------------------------

    def slope_function(
        self, start: Values, linear_slope: Mapping[str, Fraction], mode: Mode, keys: tuple[str, ...]
    ) -> tuple[numeric.Slope, Callable[[float, list[float]], Values]]:
        units = {k: _unit(start[k]) for k in keys}

        def state(offset: float, y: list[float]) -> Values:
            values = _shifted(start, linear_slope, Fraction(offset))
            for key, number in zip(keys, y):
                if number != number or number in (float("inf"), float("-inf")):
                    raise _Trouble(f"{key} is no longer finite.")
                values[key] = Quantity(Fraction(number), units[key])
            return values

        def slope(offset: float, y: list[float]) -> list[float]:
            snapshot = self.snapshot(state(offset, y), mode)
            found, unknown = self.slopes(self.rates(snapshot, mode))
            missing = [k for k in unknown if k in keys]
            if missing:
                raise _Trouble(f"The rate of change of {missing[0]} cannot be evaluated.")
            return [float(found.get(k, Fraction(0))) for k in keys]

        return slope, state

    def _integrate(
        self, branch: Branch, entered: Entered, scheduled: Fraction, until: Fraction
    ) -> None:
        """A rate reads an amount that is changing. Integrate, and watch every comparison."""
        keys = entered.numeric
        mode = entered.mode
        start = dict(branch.values)
        linear_slope = {k: v for k, v in entered.slope.items() if k not in keys}
        slope, state = self.slope_function(start, linear_slope, mode, keys)
        tracked = self._margins(branch, mode)

        def signs(offset: float, y: list[float]) -> list[int | None]:
            snapshot = self.snapshot(state(offset, y), mode)
            found: list[int | None] = []
            for item in tracked:
                assert item.margin.value is not None
                value = item.margin.value(snapshot)
                found.append(None if value is None else (value.value > 0) - (value.value < 0))
            return found

        span = float(scheduled - branch.time)
        nudge = float(self.epsilon(until)) * 2**24
        y = [float(_number(start[k])) + nudge * float(entered.slope.get(k, 0)) for k in keys]
        steps: list[tuple[Fraction, dict[str, Fraction]]] = [
            (branch.time, {k: Fraction(v) for k, v in zip(keys, y)})
        ]
        offset = 0.0
        h = span / 16
        ended: Fraction | None = None
        strayed: set[str] = set()

        def watched(at: float, values: list[float]) -> list[float]:
            """The slope, noting any comparison that differs at a point the method tries."""
            for item, was, now in zip(tracked, before, signs(at, values)):
                if was != now:
                    strayed.add(item.owner)
            return slope(at, values)

        try:
            before = signs(offset, y)
            finest = 1e-13 * max(1.0, span)
            for _ in range(STEP_LIMIT):
                if offset >= span:
                    break
                h = min(h, span - offset)
                last = offset + h >= span
                reached = span if last else offset + h
                strayed.clear()
                new, estimate = numeric.step(watched, offset, y, h)
                for item, was, now in zip(tracked, before, signs(reached, new)):
                    if was != now:
                        strayed.add(item.owner)
                if strayed and not (last and h <= finest):
                    # A comparison changes inside this step. A rate may jump there, so the
                    # step is not trusted. Approach with shorter steps, and cross only with
                    # one as short as the run resolves.
                    if h > finest:
                        h = h / 2
                        continue
                    offset, y = reached, new
                    # A stock whose own floor was reached is empty. The located value is
                    # within the run's resolution of zero, and is recorded as zero.
                    y = [
                        0.0 if k in strayed and k in self.drawn and abs(v) <= self.absolute else v
                        for k, v in zip(keys, y)
                    ]
                    ended = branch.time + Fraction(offset)
                    branch.crossed = tuple(sorted(strayed))
                    break
                err = numeric.error(y, new, estimate, self.relative, self.absolute)
                if err > 1.0:
                    h = numeric.next_step(h, err)
                    continue
                offset, y = reached, new
                at = scheduled if last else branch.time + Fraction(offset)
                steps.append((at, dict(zip(keys, map(Fraction, y)))))
                h = numeric.next_step(h, err)
            else:
                raise _Trouble(f"{STEP_LIMIT} numerical steps did not reach the next change.")
        except _Trouble as trouble:
            because = f"Numerical integration stopped. {trouble}"
            for key in keys:
                self.lose(branch, key, because, "A rate that can be evaluated along the way.")
            branch.report(
                Diagnostic(
                    "integration-stopped",
                    Severity.OPEN,
                    keys,
                    f"How do {', '.join(keys)} continue?",
                    because,
                    "A rate that can be evaluated along the way, or a published threshold.",
                    at=self.quantity(branch.time + Fraction(offset)),
                )
            )
            ended = branch.time + Fraction(offset)
        if ended is not None:
            steps.append((ended, dict(zip(keys, map(Fraction, y)))))
        end = ended if ended is not None else scheduled
        for key, number in zip(keys, y):
            if key in branch.values:
                branch.values[key] = Quantity(Fraction(number), _unit(start[key]))
        self._move(
            branch, entered, start, end - branch.time, keys, steps, inexact_end=ended is not None
        )

    # ----- one whole run -----------------------------------------------------------

    def execute(self, opening: Branch, until: Fraction) -> list[Branch]:
        """Advance from an opening to the horizon. Returns every history that remains possible."""
        finished: list[Branch] = []
        pending = [opening]
        while pending:
            branch = pending.pop(0)
            for settled, entered in self.settle(branch, until):
                if entered is None or settled.stopped or settled.time >= until:
                    self._close(settled, entered)
                    finished.append(settled)
                    continue
                self.advance(settled, entered, until)
                if settled.stopped:
                    self._close(settled, None)
                    finished.append(settled)
                else:
                    pending.append(settled)
        return sorted(finished, key=lambda b: b.choices)

    def _close(self, branch: Branch, entered: Entered | None) -> None:
        mode = entered.mode if entered is not None else self._mode(branch, branch.values)
        rates = entered.rates if entered is not None else {}
        branch.segments.append(
            Segment(branch.time, branch.time, dict(branch.values), {}, mode, rates)
        )


def _shifted(values: Mapping[str, StartValue], slope: Mapping[str, Fraction], span: Fraction) -> Values:
    moved = dict(values)
    if span == 0:
        return moved
    for key, rate in slope.items():
        value = moved.get(key)
        if isinstance(value, Quantity) and rate != 0:
            moved[key] = Quantity(value.value + rate * span, value.unit)
    return moved


def _same(a: object, b: object) -> bool:
    return a == b and type(a) is type(b)


def _unit(value: StartValue) -> Unit:
    assert isinstance(value, Quantity)
    return value.unit


def _number(value: StartValue) -> Fraction:
    assert isinstance(value, Quantity)
    return value.value


def _first_crossing(
    margin: Callable[[Fraction], Quantity | None], span: Fraction
) -> Fraction | None:
    """Where a margin that is not a straight line first changes sign, within a stretch."""

    def sign(offset: Fraction) -> int | None:
        value = margin(offset)
        return None if value is None else (value.value > 0) - (value.value < 0)

    pieces = 64
    start = sign(span / (pieces * 2**20))
    if start is None:
        return None
    low = Fraction(0)
    for i in range(1, pieces + 1):
        high = span * i / pieces
        if sign(high) != start:
            for _ in range(60):
                middle = (low + high) / 2
                if sign(middle) != start:
                    high = middle
                else:
                    low = middle
            return Fraction(float(high))
        low = high
    return None


__all__ = [
    "Branch",
    "Engine",
    "Entered",
    "Lost",
    "Mode",
    "Nothing",
    "Occurrence",
    "Segment",
    "Wait",
    "ConditionInfo",
]

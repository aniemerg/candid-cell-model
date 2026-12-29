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

from collections.abc import Callable, Iterable, Mapping, Sequence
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
    RateInfo,
    RelationDecl,
    Value,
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

SEARCH_POINTS = 256
"""Points at which a condition that is not a straight line is sampled on each stretch."""

SEARCH_TEXT = (
    f"a search at {SEARCH_POINTS} points along each stretch for a condition that is not a straight line"
)

CREEP_LIMIT = 64
"""Shortest steps in a row that touch a comparison without passing it, before the engine stops there."""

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
    exact: bool = True
    """Whether the instant the spell began is exact. Its completion is then exact too."""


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
    blocked: frozenset[str] = frozenset()
    """Rates the engine could not give during this stretch."""
    curved: frozenset[str] = frozenset()
    """Rates whose opening value was extrapolated along a curve, and so is approximate."""
    exact_start: bool = True
    """Whether the time this stretch opens at is exact."""


@dataclass
class Branch:
    """One history being advanced."""

    time: Fraction
    values: Values
    waits: dict[str, Wait]
    lost: dict[str, Lost] = field(default_factory=dict)
    gaps: dict[str, list[tuple[Fraction, Fraction, Lost]]] = field(default_factory=dict)
    approx: dict[str, Fraction] = field(default_factory=dict)
    """Since when each value has been approximate."""
    cleared: dict[str, list[tuple[Fraction, Fraction]]] = field(default_factory=dict)
    """Past spells in which a fact was approximate, each ended by an exact write."""
    spent: set[str] = field(default_factory=set)
    armed: dict[str, bool] = field(default_factory=dict)
    retired: set[str] = field(default_factory=set)
    blocked: dict[str, Lost] = field(default_factory=dict)
    held: dict[str, Quantity | None] | None = None
    log: list[Occurrence] = field(default_factory=list)
    segments: list[Segment] = field(default_factory=list)
    choices: tuple[str, ...] = ()
    findings: list[Diagnostic] = field(default_factory=list)
    """The first instant that was located numerically. Every later time is approximate."""
    boundaries: int = 0
    stalls: int = 0
    crossed: tuple[str, ...] = ()
    """Whose comparison changed at the last located boundary."""
    held_back: bool = False
    """Whether the last stretch ended pressed against a comparison it could not pass."""
    located: Located | None = None
    """What the last stretch located numerically, until the next instant has been entered."""
    stirred: bool = False
    """Whether something changed at the current instant: an input, an event, or a comparison."""
    scale: dict[str, float] = field(default_factory=dict)
    """The largest size each integrated amount has had. Its error is judged against this."""
    recent: tuple[Fraction, ...] = ()
    """The last few times between located changes."""
    streak: Fraction = Fraction(0)
    """When the present run of shortening gaps began."""
    stopped: bool = False
    opening: Values = field(default_factory=dict)
    tainted: set[str] = field(default_factory=set)
    """Facts an undecided event may still set. No later write makes them known."""
    late: set[str] = field(default_factory=set)
    """Events that acted at ``late_at`` because their condition holds just after it."""
    late_at: Fraction | None = None
    now_exact: bool = True
    """Whether the current instant's time is exact."""
    coarse: bool = False
    """Whether held rates are approximate from here on: a numerical step, or rounding."""
    resumed: bool = False

    def copy(self) -> Branch:
        return replace(
            self,
            tainted=set(self.tainted),
            late=set(self.late),
            scale=dict(self.scale),
            values=dict(self.values),
            waits={k: replace(w) for k, w in self.waits.items()},
            lost=dict(self.lost),
            gaps={k: list(v) for k, v in self.gaps.items()},
            approx=dict(self.approx),
            cleared={k: list(v) for k, v in self.cleared.items()},
            spent=set(self.spent),
            armed=dict(self.armed),
            retired=set(self.retired),
            blocked=dict(self.blocked),
            held=None if self.held is None else dict(self.held),
            log=list(self.log),
            segments=list(self.segments),
            findings=list(self.findings),
        )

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
    curved: frozenset[str] = frozenset()
    raw: Values = field(default_factory=dict)
    """The carried values the snapshot was worked out from."""
    ahead: Rates = field(default_factory=dict)
    """The rates a very short way past the instant. A rate that starts from zero shows here."""


@dataclass(frozen=True)
class Located:
    """Comparisons whose change was located numerically, and the state just before it.

    The located state lies a hair past the threshold. What the description
    says happens there is judged as it would be on the threshold itself.
    """

    items: tuple[tuple[int, int], ...]
    """Each comparison, by its place among those the engine follows, and the side it was on."""
    values: Values
    mode: Mode
    rates: Rates
    reach: Fraction
    """The time between that state and the located one."""


@dataclass(frozen=True)
class _Tracked:
    """A comparison the engine follows, and whether it matters while rates are held."""

    owner: str
    margin: Margin
    of_rate: bool
    floor: bool = False
    """Whether this is the floor of an amount at zero, which the engine watches unasked."""


class _Trouble(Exception):
    """A numerical stretch met a value it cannot evaluate."""


class Engine:
    """Everything about one run that does not change as time advances."""

    def __init__(self, run: Run, *, check_relations: bool = True) -> None:
        self.run = run
        self.relations_checked = check_relations
        """Whether the run's check solves the starting balances exactly. The float core does not."""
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
        # Two objectives with no order choose nothing. The check reports that as an open question.
        published = list(model.objectives().values())
        self.aims = list(published[0].aims) if len(published) == 1 else []
        self.aim_reads = {read for aim in self.aims for read in aim.reads}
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
        mentioned = {read for b in self.balances.values() for read in b.reads} | self.aim_reads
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
        self.draw: dict[str, dict[str, Fraction]] = {}
        for key, changes in self.effects.items():
            if key in self.laws:
                continue
            for fact, per in changes:
                if per < 0 and fact in self.facts:
                    self.claimants.setdefault(fact, []).append(key)
                    drawn = self.draw.setdefault(fact, {})
                    drawn[key] = drawn.get(key, Fraction(0)) - per
        # Every amount that some rate changes has a floor at zero, whoever changes it.
        self.floored = sorted(
            {
                fact
                for changes in self.effects.values()
                for fact, _ in changes
                if fact in self.facts and self.facts[fact].kind in (FactKind.AMOUNT, FactKind.COUNT)
            }
        )
        self.pooled = self._pooled()
        self._group_reads: dict[int, frozenset[str]] = {}
        self._related: dict[str, frozenset[str]] = {}
        """For a rate, itself, the stocks it draws on and everyone it is pooled with."""
        """What each group of pooled claimants reads, by the identity of its member set."""
        self.depends = {key: self._depends(key) for key in self.effects}
        self.event_sets = {e.key: tuple(a.fact for a in e.sets) for e in self.events}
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
        self.used: set[str] = set()
        """Which approximations this run made: integration, search, rounding."""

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

    def _pooled(self) -> dict[str, tuple[frozenset[str], frozenset[str]]]:
        """For each claimant, everyone its grant can depend on through shared stocks, and those policies."""
        # Claimants of one shared stock belong together, and so on from stock to stock.
        # Each group is found once and its two sets are shared by every member, so a cell
        # in which most rates meet through a few common stocks stays within reach.
        leader: dict[str, str] = {}

        def lead(key: str) -> str:
            root = key
            while leader.get(root, root) != root:
                root = leader[root]
            while leader.get(key, key) != root:
                leader[key], key = root, leader[key]
            return root

        for stock, claimants in self.claimants.items():
            if stock in self.shares and claimants:
                first = lead(claimants[0])
                for other in claimants[1:]:
                    leader[lead(other)] = first
        members: dict[str, set[str]] = {}
        policies: dict[str, set[str]] = {}
        for stock, claimants in self.claimants.items():
            if stock in self.shares and claimants:
                root = lead(claimants[0])
                members.setdefault(root, set()).update(claimants)
                policies.setdefault(root, set()).update(self.shares[stock])
        groups = {
            root: (frozenset(group), frozenset(policies[root])) for root, group in members.items()
        }
        found: dict[str, tuple[frozenset[str], frozenset[str]]] = {}
        for key in self.governed:
            root = lead(key)
            found[key] = groups[root] if root in groups else (frozenset({key}), frozenset())
        return found

    def _depends(self, key: str, snapshot: Values | None = None) -> frozenset[str]:
        """Facts whose amount enters the rate of ``key``, directly or through a control or a share.

        With a state, a rate that is switched off in that state reads nothing.
        """

        def reads(info: RateInfo) -> tuple[str, ...]:
            if snapshot is not None and info.active is not None:
                return info.active(snapshot)
            return info.value_reads

        if key in self.laws:
            return frozenset(self.laws[key].reads)
        found: set[str] = set()
        members, policies = self.pooled[key]
        if snapshot is None and id(members) in self._group_reads:
            # With no state to judge by, every member of a group reads the same facts.
            return self._group_reads[id(members)]
        for member in members:
            controls = self.controls.get(member, [])
            for control in controls:
                found.update(reads(self.model.controls()[control].rate))
            if snapshot is not None and len(controls) == 1:
                # A replacement that has a value without the flow's own rate does not read
                # it in this state, and the flow's formula then reads nothing either.
                replacement = self.model.controls()[controls[0]].rate.value
                if replacement is not None and replacement(snapshot) is not None:
                    continue
            found.update(reads(self.governed[member].rate))
        for policy in policies:
            found.update(reads(self.model.shares()[policy].capacity))
        if snapshot is None:
            self._group_reads[id(members)] = frozenset(found)
            return self._group_reads[id(members)]
        return frozenset(found)

    def _decides(self, key: str, snapshot: Values) -> frozenset[str]:
        """Everything the rate of ``key`` is decided by in one state, its switch included.

        A rate that is switched off reads no amount, and is still decided by
        whatever its condition reads. If that is approximate, so is the rate.
        """

        def switches(info: RateInfo) -> set[str]:
            found = {read for margin in info.margins for read in margin.reads}
            if info.condition is not None:
                found.update(info.condition.reads)
            return found

        found = set(self._depends(key, snapshot))
        if key in self.laws:
            law = self.laws[key]
            if law.until is not None:
                found.update(law.until.reads)
            return frozenset(found)
        members, policies = self.pooled[key]
        for member in members:
            found.update(switches(self.governed[member].rate))
            for control in self.controls.get(member, []):
                found.update(switches(self.model.controls()[control].rate))
        for policy in policies:
            found.update(switches(self.model.shares()[policy].capacity))
        return frozenset(found)

    def _hangs_on(
        self, condition: ConditionInfo, snapshot: Values, unsure: set[str], mode: Mode
    ) -> bool:
        """Whether a condition is decided by values that are only approximately known.

        ``off & ~f`` is false whatever ``f`` is while ``off`` is false. A
        condition that is decided without the approximate values is exact.
        """
        reads = self._through(condition.reads, mode)
        if not reads & unsure:
            return False
        if condition.holds is None or set(condition.reads).intersection(self.recovered):
            return True
        blind = {k: v for k, v in snapshot.items() if k not in unsure}
        return condition.holds(blind) is None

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
        for stock in self.floored:

            def amount(snapshot: Mapping[str, StartValue], stock: str = stock) -> Quantity | None:
                value = snapshot.get(stock)
                return value if isinstance(value, Quantity) else None

            found.append(_Tracked(stock, Margin(f"{stock} >= 0", ">=", (stock,), amount), False, True))
        return found

    def refusals(self) -> tuple[Diagnostic, ...]:
        """Findings that make the description itself unusable. A question that fails is not one."""
        found = [
            d
            for d in self.run.check(self.relations_checked)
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
                elif at.value < 0:
                    found.append(
                        Diagnostic(
                            "before-the-start",
                            Severity.ERROR,
                            (key,),
                            f"What is {key} when the run opens?",
                            f"It is given a change at {at}, before the run begins at zero.",
                            "Its value at the start, and only the changes after it.",
                        )
                    )
        by_quantity: dict[str, list[str]] = {}
        for key, law in self.laws.items():
            assert law.of is not None
            by_quantity.setdefault(law.of, []).append(key)
        for quantity, laws in by_quantity.items():
            if len(laws) > 1:
                found.append(
                    Diagnostic(
                        "two-laws",
                        Severity.ERROR,
                        (quantity, *sorted(laws)),
                        f"Which law gives the rate of change of {quantity}?",
                        f"{' and '.join(sorted(laws))} each say what it equals.",
                        "One law for the quantity. Contributions that add are written as flows.",
                    )
                )
        for event in self.events:
            if event.wait is not None and event.wait.duration.value < 0:
                found.append(
                    Diagnostic(
                        "negative-wait",
                        Severity.ERROR,
                        (event.key,),
                        f"How long does {event.key} wait?",
                        f"It waits {event.wait.duration}, which is less than no time.",
                        "A duration of zero or more.",
                    )
                )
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
        """How an approximate answer was approximated: every approximation this run made."""
        reading = self.run.interpretation
        integration = f"numerical integration to a relative tolerance of {float(reading.tolerance):g}"
        rounding = "held rates rounded to sixteen digits once their exact fractions grew too long"
        parts: list[str] = []
        if self.numerical_grid:
            parts.append(f"every rate held over numerical steps of {reading.step}")
        if "integration" in self.used:
            parts.append(integration)
        if "rounding" in self.used:
            parts.append(rounding)
        if "search" in self.used:
            parts.append(SEARCH_TEXT)
        if not parts:
            # Rates held between sensing instants leave nothing to integrate numerically.
            parts.append(rounding if self.grid is not None else integration)
        return ", and ".join(parts)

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
        for finding in run.check(self.relations_checked):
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
        branch.coarse = self.numerical_grid
        return branch

    # ----- evaluating one state -------------------------------------------------

    def _mode(self, branch: Branch, values: Mapping[str, StartValue]) -> Mode:
        """Which balances apply and which laws have ended, judged on one state."""
        base: Values = {**self.constants, **self.parameters, **values}
        chosen: set[str] = set()
        waiting: list[str] = []
        for key, relation in self.balances.items():
            if relation.during is None or relation.during.holds is None:
                chosen.add(key)
                continue
            holds = relation.during.holds(base)
            if holds is True:
                chosen.add(key)
            elif holds is None:
                waiting.append(key)
        # A condition may read an unknown that the balances already in force recover.
        # Each balance it brings into force can settle the condition of another.
        while waiting and self.free:
            found = self._recover(base, chosen)
            state = {**base, **found} if isinstance(found, dict) else base
            newly = []
            for key in waiting:
                during = self.balances[key].during
                assert during is not None and during.holds is not None
                if during.holds(state) is True:
                    newly.append(key)
            if not newly:
                break
            chosen.update(newly)
            waiting = [key for key in waiting if key not in chosen]
        active = [key for key in self.balances if key in chosen]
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
        found = self._recover(snapshot, mode.balances)
        if isinstance(found, dict):
            snapshot.update(found)
        elif trouble is not None:
            trouble.append(found)
        return snapshot

    def _recover(
        self, state: Values, balances: Iterable[str]
    ) -> dict[str, Quantity] | Inconsistent | Unresolved:
        """What these balances give for the unknowns in one state."""

        def probing(relation: RelationDecl) -> linear.Probe:
            assert relation.value is not None
            evaluate = relation.value
            return lambda unknowns: evaluate({**state, **unknowns})

        def aiming(evaluate: Value) -> linear.Probe:
            return lambda unknowns: evaluate({**state, **unknowns})

        wanted = set(balances)
        # A relation that reads a value no longer known says nothing here. That is not a
        # relation that bends, and it must not be reported as one.
        available = state.keys() | {unknown.key for unknown in self.free}
        reading = [(key, self.balances[key].reads) for key in self.balances if key in wanted]
        reading += [(aim.text, aim.reads) for aim in self.aims]
        for key, reads in reading:
            absent = [read for read in reads if read not in available]
            if absent:
                return Unresolved(f"{key} reads {absent[0]}, which is not known in this state.")
        return linear.determined(
            {key: probing(self.balances[key]) for key in self.balances if key in wanted},
            self.free,
            [
                linear.Aim(aim, aiming(aim.value))
                for aim in self.aims
                if aim.value is not None
            ],
        )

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
        requested: Rates = {key: self._request(key, snapshot, branch) for key in self.governed}
        granted: Rates = dict(requested)
        limits: dict[str, list[tuple[str, Quantity]]] = {}
        undecided: set[str] = set()
        short: set[str] = set()
        for stock, claimants in self.claimants.items():
            policies = self.shares.get(stock, [])
            requests = {c: requested[c] for c in claimants}
            if not policies:
                asking = [
                    c for c, r in requests.items() if r is None or r.value * self.draw[stock][c] > 0
                ]
                if len({c.rsplit(".", 1)[0] for c in asking}) > 1:
                    undecided.update(asking)
                    if branch is not None:
                        branch.report(self._unshared(stock, sorted(asking), branch.time))
                continue
            share = self.model.shares()[policies[0]]
            capacity = share.capacity.value(snapshot) if share.capacity.value else None
            if capacity is not None and capacity.value < 0:
                undecided.update(claimants)
                if branch is not None:
                    branch.report(
                        Diagnostic(
                            "negative-capacity",
                            Severity.OPEN,
                            (stock, policies[0]),
                            f"How much may be drawn from {stock}?",
                            f"{policies[0]} gives a capacity of {capacity}, which is less than nothing.",
                            "A capacity of zero or more.",
                            at=self.quantity(branch.time),
                        )
                    )
                continue
            if len(policies) > 1 or capacity is None or any(r is None for r in requests.values()):
                undecided.update(claimants)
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
            # A policy shares what is drawn from its stock. A cycle that spends three units
            # of the stock for each unit of its extent draws at three times its rate.
            per = {c: self.draw[stock][c] for c in claimants}
            every = {c: r.value * per[c] for c, r in requests.items() if r is not None}
            # A policy limits what is drawn. A claimant whose rate runs the other way puts
            # material back: it draws nothing, takes no part in the sharing, and what it
            # returns does not raise the capacity the owner published.
            asked = {c: draw for c, draw in every.items() if draw > 0}
            shared: dict[str, Fraction] = {c: draw for c, draw in every.items() if draw <= 0}
            total = sum(asked.values(), Fraction(0))
            room = capacity.value
            if total > room:
                short.add(stock)
            if share.policy == "proportional":
                factor = min(Fraction(1), room / total) if total else Fraction(0)
                shared.update({c: draw * factor for c, draw in asked.items()})
            else:
                left = room
                for c in share.order:
                    if c in asked:
                        shared[c] = min(asked[c], left)
                        left = left - shared[c]
                # Claimants the policy does not rank come after those it does. Among
                # themselves they have no order, so a shortfall between them is not decided.
                unranked = sorted(set(asked) - set(share.order))
                wanting = list(unranked)
                wanted = sum((asked[c] for c in unranked), Fraction(0))
                if wanted <= left:
                    shared.update({c: asked[c] for c in unranked})
                elif len(wanting) == 1 or left == 0:
                    # One claimant takes what is left. Nothing left is nothing for each.
                    shared.update({c: min(asked[c], left) for c in unranked})
                else:
                    undecided.update(wanting)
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
            for c, draw in shared.items():
                rate = requests[c]
                assert rate is not None
                limits.setdefault(c, []).append((stock, Quantity(draw / per[c], rate.unit)))
        for c, found in limits.items():
            granted[c] = min(rate for _, rate in found)
            pools = sorted(stock for stock, _ in found)
            if len(short.intersection(pools)) > 1:
                # Two owners each cut the same claimant. What one releases the other could
                # grant to someone else, and no author says how the two are settled together.
                involved = sorted({k for stock in pools for k in self.claimants[stock]})
                undecided.update(involved)
                if branch is not None:
                    branch.report(
                        Diagnostic(
                            "joint-grant",
                            Severity.OPEN,
                            (c, *pools),
                            f"How are the policies on {' and '.join(pools)} settled together for {c}?",
                            f"{c} draws on each, and neither can meet every request. What one "
                            "policy leaves unused by cutting it, the other could grant to someone else.",
                            "One rule that grants across these stocks together.",
                            at=self.quantity(branch.time),
                        )
                    )
        for c in undecided:
            granted[c] = None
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
        self,
        branch: Branch,
        event: EventDecl,
        code: str,
        question: str,
        because: str,
        needed: str,
        *,
        report: bool = True,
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
        # The event may still act at a time nobody can give. What it sets stays unknown
        # even if another event writes the same fact in the meantime.
        branch.tainted.update(assignment.fact for assignment in event.sets)
        if report and (changed or code == "missing-history"):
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
        """A stretch far shorter than any the run resolves. It is used to look just past an instant.

        Time is exact, so the stretch can be as short as it needs to be. At 2⁻²⁰⁰ of the
        horizon it is shorter than any time between two changes that a description
        written by a person will produce.
        """
        return (until if until > 0 else Fraction(1)) / 2**200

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
            previous_rates: Rates = {}
            disagreeing: tuple[Mapping[str, Fraction], Mapping[str, Fraction]] = ({}, {})
            switching: tuple[Rates, Rates] = ({}, {})
            lost_something = False
            entered: Entered | None = None
            ended_now = False
            for attempt in range(12):
                probe = _shifted(branch.values, heading, eps) if attempt else branch.values
                mode = self._mode(branch, probe)
                # A law whose stopping condition holds at this instant has ended for good,
                # even if what it compared with moves on. One whose condition is strict has
                # no first instant at which it holds, and ends here as well.
                if mode.retired - branch.retired:
                    branch.retired |= mode.retired
                    if attempt:
                        ended_now = True
                        break
                trouble: list[Inconsistent | Unresolved] = []
                snapshot = self.snapshot(probe, mode, trouble)
                for found in trouble:
                    self._report_balances(branch, found)
                rates = self.rates(snapshot, mode, branch)
                slope, unknown = self.slopes(rates)
                for target, source in unknown.items():
                    lost_something |= self._lose_target(branch, target, source, snapshot)
                if lost_something:
                    break
                slope = {k: v for k, v in slope.items() if k in branch.values}
                signature = self._signature(snapshot, mode)
                numeric_keys = tuple(
                    k for k in self._varying(slope, mode, snapshot) if k in branch.values
                )
                agrees = attempt > 0 and signature == signatures[-1]
                if agrees and (numeric_keys or slope == previous_slope):
                    opened, curved = self._opening_rates(branch, mode, heading, eps, rates)
                    entered = Entered(
                        mode, snapshot, opened, slope, numeric_keys, curved, dict(probe), rates
                    )
                    break
                if signature in signatures[:-1] or (agrees and attempt > 8):
                    disagreeing = (previous_slope or {}, slope)
                    switching = (previous_rates, rates)
                    break
                signatures.append(signature)
                previous_slope = slope
                previous_rates = rates
                heading = slope
            if lost_something or ended_now:
                continue
            if entered is None:
                self._no_continuation(branch, *disagreeing, rates=switching)
                continue
            if entered.numeric:
                # Where amounts are integrated, look just past the instant with one very
                # short step. An amount that starts from rest shows there and nowhere else.
                raw = self._just_after(branch, entered, until)
                if raw is not None:
                    after = self.snapshot(raw, entered.mode)
                    entered = replace(
                        entered,
                        raw=raw,
                        snapshot=after,
                        ahead=self.rates(after, entered.mode, branch),
                    )
            if branch.located is not None and self._held_at_threshold(branch, entered, eps):
                continue
            for stock in self.floored:
                value = branch.values.get(stock)
                if not isinstance(value, Quantity) or value.value > 0:
                    continue
                later = entered.raw.get(stock)
                falling = entered.slope.get(stock, 0) < 0 or (
                    stock in entered.numeric
                    and isinstance(later, Quantity)
                    and later.value < value.value
                )
                if falling and self._overdrawn(branch, stock, entered):
                    lost_something = True
            if lost_something:
                continue
            return entered

    def _opening_rates(
        self, branch: Branch, mode: Mode, heading: Mapping[str, Fraction], eps: Fraction, rates: Rates
    ) -> tuple[Rates, frozenset[str]]:
        """Each rate at the instant itself, on the side just after it.

        The rates were evaluated a very short way ahead, to be on the right
        side of every comparison. Two further points give the value at the
        instant: exactly where a rate is a straight line in what it reads, and
        approximately where it curves. The curved ones are named.
        """
        if mode.held is not None or not heading:
            return rates, frozenset()
        further: list[Rates] = []
        for k in (2, 3):
            probe = _shifted(branch.values, heading, k * eps)
            if self._mode(branch, probe) != mode:
                return rates, frozenset()
            further.append(self.rates(self.snapshot(probe, mode), mode, branch))
        two, three = further
        opened: Rates = {}
        curved: set[str] = set()
        for key, one in rates.items():
            a, b = two.get(key), three.get(key)
            if one is None or a is None or b is None:
                opened[key] = one
                continue
            opened[key] = Quantity(2 * one.value - a.value, one.unit)
            if b.value - a.value != a.value - one.value:
                curved.add(key)
        return opened, frozenset(curved)

    def _just_after(self, branch: Branch, entered: Entered, until: Fraction) -> Values | None:
        """The state a very short time after this instant, following the laws in force.

        A straight look ahead misses an amount that starts from rest. One short
        step of the integrator does not.
        """
        keys = entered.numeric
        start = dict(branch.values)
        linear_slope = {k: v for k, v in entered.slope.items() if k not in keys}
        slope, state = self.slope_function(start, linear_slope, entered.mode, keys, entered.rates)
        y = [float(_number(start[k])) for k in keys]
        remaining = float(until - branch.time if until > branch.time else until)
        scales = [max(branch.scale.get(k, 0.0), abs(v)) for k, v in zip(keys, y)]
        try:
            short = 1e-13 * min(remaining, _timescale(scales, slope(0.0, y)))
            after, _ = numeric.step(slope, 0.0, y, short)
            return state(short, after)
        except (_Trouble, OverflowError, ZeroDivisionError):
            return None

    def _signature(self, snapshot: Values, mode: Mode) -> tuple[object, ...]:
        signs: list[object] = [mode.balances, mode.retired]
        for tracked in self.tracked:
            assert tracked.margin.value is not None
            value = tracked.margin.value(snapshot)
            signs.append(None if value is None else (value.value > 0) - (value.value < 0))
        return tuple(signs)

    def _varying(self, slope: Mapping[str, Fraction], mode: Mode, snapshot: Values) -> tuple[str, ...]:
        """Amounts fed by a rate that reads an amount that is itself changing.

        A rate that is switched off in this state reads nothing, so it does not
        make the amounts it mentions a matter for numerical integration.
        """
        if mode.held is not None:
            return ()
        moving = {k for k, v in slope.items() if v != 0}
        through_balances: set[str] = set(self.aim_reads)
        for key in mode.balances:
            through_balances.update(self.balances[key].reads)
        through_balances -= set(self.recovered)
        varying: set[str] = set()
        # Every member of one group of pooled claimants reads the same facts in one state.
        read_by_group: dict[int, frozenset[str]] = {}

        def reads_now(key: str) -> frozenset[str]:
            if key in self.laws:
                return self._depends(key, snapshot)
            group = id(self.pooled[key][0])
            if group not in read_by_group:
                read_by_group[group] = self._depends(key, snapshot)
            return read_by_group[group]

        grew = True
        while grew:
            grew = False
            for key in self.depends:
                if key in varying or key in mode.retired:
                    continue
                expanded = set(reads_now(key))
                if expanded.intersection(self.recovered):
                    expanded |= through_balances
                if expanded & moving:
                    varying.add(key)
                    moving.update(target for target, _ in self.effects[key])
                    grew = True
        return tuple(sorted({target for key in varying for target, _ in self.effects[key]}))

    def _lose_target(
        self, branch: Branch, target: str, source: str, snapshot: Values | None = None
    ) -> bool:
        blocked = branch.blocked.get(source)
        if blocked is not None:
            return self.lose(branch, target, blocked.reason, blocked.needs)
        declared = self.governed.get(source)
        reads = declared.rate.reads if declared is not None else self.laws[source].reads
        missing = sorted(r for r in reads if r in branch.lost)
        # An unknown the balances, or the objective, leave a range for is absent from the state.
        undecided = sorted(
            r for r in reads if snapshot is not None and r in self.recovered and r not in snapshot
        )
        # A finding about anyone this rate shares a stock with, or about the stock, explains it.
        related = self._related.get(source)
        if related is None:
            # Worked out once for each rate: a run that loses many amounts asks again and again.
            found = {source, *(stock for stock, drawn in self.draw.items() if source in drawn)}
            if source in self.pooled:
                found.update(self.pooled[source][0])
            related = self._related[source] = frozenset(found)
        asked = [f for f in branch.findings if related.intersection(f.where)]
        if asked:
            why, needs = f"{asked[0].question} {asked[0].because}", asked[0].needed
        elif missing:
            why = f"The rate of {source} reads {', '.join(missing)}. {branch.lost[missing[0]].reason}"
            needs = branch.lost[missing[0]].needs
        elif undecided:
            settled_by = "the balances and the objective" if self.aims else "the balances"
            why = (
                f"The rate of {source} reads {', '.join(undecided)}, "
                f"and {settled_by} do not give {'it' if len(undecided) == 1 else 'them'} one value."
            )
            needs = "One more relation" + (", or a tie policy in the objective." if self.aims else ".")
            branch.report(
                Diagnostic(
                    "undecided-rate",
                    Severity.OPEN,
                    (source, *undecided),
                    f"What is the rate of {source}?",
                    why,
                    needs,
                    at=self.quantity(branch.time),
                )
            )
        else:
            why = f"The rate of {source} cannot be evaluated in this state."
            needs = "A rate defined in this state, or a condition that switches it off here."
            branch.report(
                Diagnostic(
                    "undefined-rate",
                    Severity.OPEN,
                    (source,),
                    f"What is the rate of {source} in this state?",
                    "Its formula has no value here, as when it divides by an amount that is zero.",
                    needs,
                    at=self.quantity(branch.time),
                )
            )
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
                    "Relations that are linear in the unknowns and read known values, or a solver for these.",
                    at=self.quantity(branch.time),
                )
            )

    def _held_at_threshold(self, branch: Branch, entered: Entered, eps: Fraction) -> bool:
        """Whether a threshold just located numerically leaves no way on. Reports it if so.

        A located state lies a hair past its threshold, so the laws read there
        are those of the far side. Exact arithmetic would stand on the threshold
        itself and ask where the amounts head. This asks the same. If the laws
        of the far side send the amounts back, both sides push toward the
        threshold. If they leave the amounts at rest, the amounts rest on the
        threshold, and that is consistent only if the comparison reads there as
        it does past it.
        """
        located, branch.located = branch.located, None
        assert located is not None

        def side(value: Fraction) -> int:
            return (value > 0) - (value < 0)

        here = self.snapshot(branch.values, entered.mode)
        onward = self.snapshot(_shifted(branch.values, entered.slope, eps), entered.mode)
        near = self.snapshot(located.values, located.mode)
        near_slope, _ = self.slopes(located.rates)
        near_slope = {k: v for k, v in near_slope.items() if k in located.values}
        approach = self.snapshot(_shifted(located.values, near_slope, eps), located.mode)
        stuck: list[str] = []
        for index, was in located.items:
            item = self.tracked[index]
            if not item.of_rate or item.floor or item.owner in branch.lost:
                continue
            value = item.margin.value
            assert value is not None
            far, far_next, before, before_next = value(here), value(onward), value(near), value(approach)
            if far is None or far_next is None or before is None or before_next is None:
                continue
            now = side(far.value)
            if now == 0 or now == was or side(before.value) != was:
                continue  # on the threshold itself, which is judged exactly, or not past it
            speed = (before_next.value - before.value) / eps
            if side(speed) != -was or abs(before.value) > 4 * abs(speed) * located.reach:
                continue  # the amounts were not carried across: rounding touched the threshold
            heading = side(far_next.value - far.value)
            if heading == 0 and entered.numeric:
                later = value(entered.snapshot)
                if later is not None:
                    heading = side(later.value - far.value)
            if heading == now:
                continue  # the far side carries the amounts on
            op = item.margin.comparison
            on_it = op in (">=", "<=", "==")
            past_it = {">": now > 0, ">=": now > 0, "<": now < 0, "<=": now < 0}.get(op, op == "!=")
            if heading == 0 and on_it == past_it:
                continue  # the amounts rest on the threshold, and the comparison agrees
            stuck.append(item.owner)
        if not stuck:
            return False
        self._no_continuation(branch, {}, {}, owners=tuple(sorted(set(stuck))))
        return True

    def _sources(self, owners: Iterable[str]) -> set[str]:
        """The flows and cycles whose rate a comparison of each owner decides."""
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
        return sources

    def _no_continuation(
        self,
        branch: Branch,
        one: Mapping[str, Fraction],
        other: Mapping[str, Fraction],
        rates: tuple[Rates, Rates] = ({}, {}),
        owners: tuple[str, ...] = (),
    ) -> None:
        """Report a boundary at which no choice of rates agrees with where it leads.

        The rates named are those that switch there. A rate that is the same
        whichever way the others fall is not in question, and stays known.
        """
        differing = sorted(
            k for k in {*one, *other} if one.get(k, 0) != other.get(k, 0) and k in branch.values
        )
        first, second = rates
        sources = sorted(self._sources(owners)) or sorted(
            key
            for key, changes in self.effects.items()
            if any(target in differing for target, _ in changes)
            and not (key in first and key in second and first[key] == second[key])
        )
        if owners:
            differing = sorted(
                {target for key in sources for target, _ in self.effects[key] if target in branch.values}
            )
        because = (
            f"At this instant the rates of {', '.join(sources) or 'the laws'} switch each time the "
            "amounts start to move. Each choice of rates contradicts the direction it produces, "
            "or leaves the amounts on the boundary, where the other choice applies."
        )
        needed = (
            "A rule for the boundary itself, such as a rate that balances there. Where the "
            "amounts are meant to stop on the boundary, a comparison that excludes it, such "
            "as > in place of >=."
        )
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

    def _overdrawn(self, branch: Branch, stock: str, entered: Entered) -> bool:
        draining = sorted(
            key
            for key, changes in self.effects.items()
            if (rate := entered.ahead.get(key, entered.rates.get(key))) is not None
            and rate.value * sum((per for fact, per in changes if fact == stock), Fraction(0)) < 0
        )
        who = " and ".join(draining)
        takes = "still takes" if len(draining) == 1 else "still take"
        if entered.mode.held is not None:
            because = (
                f"{stock} is empty and {who} {takes} material from it. The rates are held until "
                "the next sensing instant, and a held rate has no rule for an empty source."
            )
            needed = (
                "A sensing instant at or before the stock empties, or a rule for a held rate "
                "at an empty source."
            )
        else:
            because = (
                f"{stock} is empty and {who} {takes} material from it. "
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
                (stock, *draining),
                f"What {'does' if len(draining) == 1 else 'do'} {who} do when {stock} is empty?",
                because,
                needed,
                at=self.quantity(branch.time),
            )
        )
        changed = False
        for key in draining:
            if key not in branch.blocked:
                branch.blocked[key] = Lost(branch.time, because, needed)
                changed = True
        return changed

    # ----- settling one instant ---------------------------------------------------

    def install(self, branch: Branch) -> None:
        """Install supplied inputs due now. A signal's new value applies from its stated time."""
        for key, signal in self.signals.items():
            for at, value in signal.steps:
                if self._duration(at, "a signal change") == branch.time:
                    if branch.values.get(key) != value:
                        branch.stirred = True
                    branch.values[key] = value

    def settle(self, branch: Branch, until: Fraction) -> list[tuple[Branch, Entered | None]]:
        if branch.late_at != branch.time:
            branch.late, branch.late_at = set(), branch.time
        branch.stirred = bool(branch.crossed)
        self.install(branch)
        return self._settle(branch, until, frozenset(), 0, None)

    def _settle(
        self,
        branch: Branch,
        until: Fraction,
        forced: frozenset[str],
        passes: int,
        basis: Entered | None,
    ) -> list[tuple[Branch, Entered | None]]:
        """Settle one instant. ``basis`` is the state just after it, on which late events are judged."""
        seen: list[tuple[Values, frozenset[str], tuple[tuple[str, bool], ...]]] = []
        while True:
            passes += 1
            now = (dict(branch.values), frozenset(branch.spent), tuple(sorted(branch.armed.items())))
            if passes > SAME_INSTANT_LIMIT or now in seen:
                self._unsettled(branch, repeated=now in seen)
                return [(branch, None)]
            seen.append(now)
            if basis is not None:
                raw, snapshot = basis.raw, basis.snapshot
            else:
                raw = branch.values
                snapshot = self.snapshot(raw, self._mode(branch, raw))
            due = self._due(branch, snapshot, forced)
            forced, basis = frozenset(), None
            if not due:
                break
            alternatives = self._arrange(branch, due, snapshot, raw)
            if len(alternatives) == 1:
                label, acting, findings = alternatives[0]
                if not acting:
                    # Every event that is due waits for another. None of them acts, and
                    # the rest of this instant settles without them.
                    self._nobody_first(branch, due)
                    continue
                self._apply(branch, acting)
                continue
            forks = [branch.copy() for _ in alternatives]
            settled: list[tuple[Branch, Entered | None]] = []
            for fork, (label, acting, findings) in zip(forks, alternatives):
                fork.choices = (*fork.choices, label)
                for finding in findings:
                    fork.report(finding)
                self._apply(fork, acting)
                settled += self._settle(fork, until, frozenset(), passes, None)
            settled = self._distinct(branch, settled)
            self._agree(settled)
            return settled
        self.sense(branch)
        entered = self.enter(branch, until)
        while self._undecidable(branch, entered):
            entered = self.enter(branch, until)
        late = self._late(branch, entered)
        if late:
            # These events have no first instant at which their condition holds. They act
            # here, and are judged, with each other, on the state just after this instant.
            branch.late |= late
            return self._settle(branch, until, late, passes, entered)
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
            # An opportunity is renewed by the state at this instant. While late events
            # are being judged on the state just after it, nothing is renewed.
            if not holds and not event.once and event.key not in branch.late and not forced:
                branch.armed[event.key] = True
            if event.wait is None or event.key in forced:
                if (holds and armed) or event.key in forced:
                    due.append(event)
            elif holds and armed:
                needed = self._duration(event.wait.duration, "a wait")
                if branch.waits[event.key].progress >= needed:
                    due.append(event)
        return due

    def _with(self, branch: Branch, raw: Values, events: Iterable[EventDecl]) -> Values:
        """The state as it would read once these events have acted.

        It is worked out again from the carried values, so a balance that
        what they set brings into force, or ends, is seen.
        """
        values = {**raw, **{s.fact: s.value for event in events for s in event.sets}}
        return self.snapshot(values, self._mode(branch, values))

    def _arrange(
        self, branch: Branch, due: list[EventDecl], snapshot: Values, raw: Values
    ) -> list[tuple[str, list[EventDecl], tuple[Diagnostic, ...]]]:
        """Decide which due events act together now. Each alternative is one admissible order."""
        deferred: set[str] = set()
        open_pairs: list[tuple[EventDecl, EventDecl, Diagnostic | None]] = []
        for i, a in enumerate(due):
            for b in due[i + 1 :]:
                why = self._conflict(branch, a, b, snapshot, raw)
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
            return self._grouped(branch, [e for e in due if e.key not in deferred], snapshot, raw)
        findings = tuple(d for _, _, d in open_pairs if d is not None)
        alternatives: list[tuple[str, list[EventDecl], tuple[Diagnostic, ...]]] = []
        for picks in product((0, 1), repeat=len(open_pairs)):
            later = set(deferred)
            ordered: list[tuple[EventDecl, EventDecl]] = []
            for pick, (a, b, _) in zip(picks, open_pairs):
                first, second = (a, b) if pick == 0 else (b, a)
                later.add(second.key)
                ordered.append((first, second))
            acting = [e for e in due if e.key not in later]
            if not acting or any(acting == other for _, other, _ in alternatives):
                continue
            names = {e.key for e in acting}
            # Name only what this alternative decides. The order of two events that both
            # wait is decided when they are reconsidered, and is named then.
            labels = [f"{a.key} acts before {b.key}" for a, b in ordered if a.key in names]
            alternatives.append(("; ".join(labels), acting, findings))
        return alternatives or [("", [], ())]

    def _grouped(
        self, branch: Branch, acting: list[EventDecl], snapshot: Values, raw: Values
    ) -> list[tuple[str, list[EventDecl], tuple[Diagnostic, ...]]]:
        """Check each event against everything else that would act with it.

        No single other event may defeat it, and yet the others together may.
        That is the same open question as a pair, with more than one writer.
        Every event in that position is treated alike, whatever it is called:
        each may act before the others or after them.
        """
        mode = self._mode(branch, raw)
        later: set[str] = set()
        undecided: list[tuple[EventDecl, str, Diagnostic | None]] = []
        for reader in acting:
            holds = reader.condition.holds
            others = [e for e in acting if e is not reader]
            if holds is None or not others or holds(snapshot) is not True:
                continue
            if holds(self._with(branch, raw, others)) is not False:
                continue
            reads = self._through(reader.condition.reads, mode)
            writers = [e for e in others if any(s.fact in reads for s in e.sets)] or others
            rules = [
                next((r for r in self.model.rules if r.covers(reader.key, w.key)), None)
                for w in writers
            ]
            if any(isinstance(r, Priority) and r.then == reader.key for r in rules):
                later.add(reader.key)
                continue
            if all(isinstance(r, Priority) for r in rules):
                continue
            names = " and ".join(w.key for w in writers)
            finding: Diagnostic | None = None
            if not all(isinstance(r, EitherOrder) for r in rules):
                finding = Diagnostic(
                    "unsettled-order",
                    Severity.OPEN,
                    (reader.key, *(w.key for w in writers)),
                    f"Does {reader.key} act when {names} come due at the same instant?",
                    f"Together, what {names} set makes the condition of {reader.key} false.",
                    "A priority between the events, or a statement that both outcomes are kept.",
                    at=self.quantity(branch.time),
                )
            undecided.append((reader, names, finding))
        now = [e for e in acting if e.key not in later]
        if not undecided:
            return [("", now, ())]
        findings = tuple(f for _, _, f in undecided if f is not None)
        alternatives: list[tuple[str, list[EventDecl], tuple[Diagnostic, ...]]] = []
        for picks in product((True, False), repeat=len(undecided)):
            waiting = {reader.key for first, (reader, _, _) in zip(picks, undecided) if not first}
            together = [e for e in now if e.key not in waiting]
            if not together or any(together == other for _, other, _ in alternatives):
                continue
            labels = [
                f"{reader.key} acts before {names}"
                if first
                else f"{names} {'act' if ' and ' in names else 'acts'} before {reader.key}"
                for first, (reader, names, _) in zip(picks, undecided)
            ]
            alternatives.append(("; ".join(labels), together, findings))
        return alternatives or [("", [], ())]

    def _nobody_first(self, branch: Branch, due: list[EventDecl]) -> None:
        """The priorities between the events due now leave none of them to act first."""
        keys = sorted(event.key for event in due)
        rules = sorted(
            str(rule)
            for rule in self.model.rules
            if isinstance(rule, Priority) and rule.first in keys and rule.then in keys
        )
        because = (
            f"Each of them waits for another: {'; '.join(rules)}. "
            "No event is left to act first, so none acts."
        )
        needed = "Priorities that leave one of these events first."
        branch.report(
            Diagnostic(
                "circular-priority",
                Severity.OPEN,
                tuple(keys),
                f"Which of {', '.join(keys)} acts first at this instant?",
                because,
                needed,
                tuple(
                    key
                    for key in self.model.unaffected_by(a.fact for event in due for a in event.sets)
                    if key not in branch.lost
                ),
                at=self.quantity(branch.time),
            )
        )
        for event in due:
            self._lose_event(
                branch, event, "circular-priority", "", because, needed, report=False
            )

    def _conflict(
        self, branch: Branch, a: EventDecl, b: EventDecl, snapshot: Values, raw: Values
    ) -> tuple[str, str, str, tuple[str, ...]] | None:
        """Why the order of two due events matters, if it does."""
        for reader, writer in ((a, b), (b, a)):
            assert reader.condition.holds is not None
            if reader.condition.holds(snapshot) is not True:
                continue
            if reader.condition.holds(self._with(branch, raw, [writer])) is False:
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
        branch.stirred = branch.stirred or bool(acting)
        mode = self._mode(branch, branch.values)
        unsure = set(branch.approx)
        judged = self.snapshot(branch.values, mode)
        # What is approximate here was already approximate as this instant was approached.
        since = branch.segments[-1].t0 if branch.segments else branch.time
        for event in acting:
            # An event that acts at an approximate time, or whose condition was judged on
            # approximate values, is approximate, and so is what it sets.
            sure = branch.now_exact and not self._hangs_on(event.condition, judged, unsure, mode)
            if not sure:
                branch.approx.setdefault(f"{event.key}.history", since)
            for assignment in event.sets:
                if assignment.fact in branch.tainted:
                    continue
                branch.values[assignment.fact] = assignment.value
                if sure and assignment.fact in branch.approx:
                    # An exact write ends the spell in which the fact was approximate.
                    branch.cleared.setdefault(assignment.fact, []).append(
                        (branch.approx.pop(assignment.fact), branch.time)
                    )
                was = branch.lost.pop(assignment.fact, None)
                if was is not None:
                    branch.gaps.setdefault(assignment.fact, []).append(
                        (was.since, branch.time, was)
                    )
                if not sure:
                    branch.approx[assignment.fact] = min(
                        since, branch.approx.get(assignment.fact, since)
                    )
            branch.log.append(
                Occurrence(
                    branch.time,
                    event.key,
                    tuple((s.fact, s.value) for s in event.sets),
                    exact=sure,
                )
            )
            if event.once:
                branch.spent.add(event.key)
            else:
                branch.armed[event.key] = False
            if event.wait is not None:
                branch.waits[event.key] = Wait()

    def _distinct(
        self, origin: Branch, settled: list[tuple[Branch, Entered | None]]
    ) -> list[tuple[Branch, Entered | None]]:
        """Where every order ends in the same state, keep one history and withdraw the question.

        An order is in question only if it changes something. If the orders
        lead to more than one state, every admissible order is kept, also
        those that agree with another, so that each can be named.
        """
        now = self.quantity(origin.time)

        def asked_here(finding: Diagnostic) -> bool:
            return finding.code == "unsettled-order" and finding.at == now and finding not in origin.findings

        def state(branch: Branch, entered: Entered | None) -> tuple[object, ...]:
            acted = sorted(
                (o.event, repr(o.sets), o.exact, o.cancelled) for o in branch.log if o.time == branch.time
            )
            return (
                branch.values,
                branch.lost,
                branch.approx,
                branch.spent,
                branch.armed,
                branch.retired,
                branch.blocked,
                branch.tainted,
                branch.waits,
                branch.held,
                branch.late,
                branch.stopped,
                entered is None,
                acted,
                [f for f in branch.findings if not asked_here(f)],
            )

        kept: list[tuple[Branch, Entered | None]] = []
        seen: list[tuple[object, ...]] = []
        for branch, entered in settled:
            found = state(branch, entered)
            if found not in seen:
                seen.append(found)
                kept.append((branch, entered))
        if len(kept) != 1 or len(settled) == 1:
            return settled
        only = kept[0][0]
        only.choices = origin.choices
        only.findings = [f for f in only.findings if not asked_here(f)]
        return kept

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
        if self.grid is None:
            return
        if (branch.time / self.grid).denominator != 1:
            # A physical schedule senses nothing between its instants. A numerical step
            # stands in for continuous response, so a change at this instant is seen at
            # once. An instant at which nothing changed, such as a stop, senses nothing,
            # so stopping and resuming leaves the history as it was.
            if not (self.numerical_grid and branch.stirred) and branch.held is not None:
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
                    self.used.add("rounding")
                    branch.coarse = True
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
            if event.key in branch.spent:
                continue
            if event.wait is not None and event.wait.duration.value != 0:
                continue  # a wait of no time is no wait
            holds = event.condition.holds
            if holds is None or not branch.armed.get(event.key, True):
                continue
            if holds(instant) is False and holds(entered.snapshot) is True:
                late.add(event.key)
        return frozenset(late)

    def _count(self, branch: Branch, entered: Entered) -> None:
        """Start, continue or interrupt each wait, judged on the settled state."""
        unsure = set(branch.approx)
        for event in self.events:
            # An event judged on an approximate value is approximate whether or not it
            # acts: that it has not acted is known no better than what it reads.
            if event.key not in branch.spent and unsure:
                if self._hangs_on(event.condition, entered.snapshot, unsure, entered.mode):
                    self._uncertain(branch, event.key)
        for event in self.events:
            if event.wait is None or event.key in branch.spent:
                continue
            assert event.condition.holds is not None
            holds = event.condition.holds(entered.snapshot)
            wait = branch.waits[event.key]
            if holds is None:
                self._undecided(branch, event)
            elif holds and branch.armed.get(event.key, True):
                if not wait.counting:
                    # A spell begins. It completes at an exact time if it began at one, and
                    # if every earlier spell it carries on from did.
                    wait.exact = (wait.exact or not wait.progress) and branch.now_exact
                wait.counting = True
            else:
                if not holds and not event.once:
                    branch.armed[event.key] = True
                if wait.counting and event.wait.on_interrupt is Interrupt.CANCEL:
                    branch.spent.add(event.key)
                    branch.log.append(
                        Occurrence(branch.time, event.key, (), exact=branch.now_exact, cancelled=True)
                    )
                if event.wait.on_interrupt is not Interrupt.PAUSE:
                    wait.progress = Fraction(0)
                elif wait.counting:
                    wait.exact = wait.exact and branch.now_exact
                wait.counting = False

    # ----- between two changes -----------------------------------------------------

    def _scheduled(self, branch: Branch, until: Fraction) -> tuple[Fraction, bool]:
        """The earliest time already known, and whether that time is exact.

        The horizon, a supplied change and a sensing instant are exact. A wait
        completes at an exact time if the spell began at one.
        """
        now = branch.time
        times: list[tuple[Fraction, bool]] = [(until, True)]
        for signal in self.signals.values():
            times += [(at.value, True) for at, _ in signal.steps if at.value > now]
        if self.grid is not None:
            times.append(((now // self.grid + 1) * self.grid, True))
        for event in self.events:
            if event.wait is None or event.key in branch.spent:
                continue
            wait = branch.waits[event.key]
            if wait.counting:
                left = event.wait.duration.value - wait.progress
                if left > 0:
                    times.append((now + left, wait.exact))
        first = min(t for t, _ in times if t > now)
        return first, any(exact for t, exact in times if t == first)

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
        scheduled, exact = self._scheduled(branch, until)
        earlier = branch.time
        branch.crossed, branch.held_back, branch.located = (), False, None
        if entered.numeric:
            self._integrate(branch, entered, scheduled, exact, until)
        else:
            self._glide(branch, entered, scheduled, exact, until)
        gap = branch.time - earlier
        if not (branch.crossed and branch.time < until):
            branch.stalls, branch.recent = 0, ()
            return
        # Evenly spaced changes, however quick, do not accumulate. A run of changes each
        # sooner than those just before it may. It is reported once the latest gap is a
        # billionth of the time the whole run of them has taken.
        shortening = branch.held_back or (bool(branch.recent) and gap < max(branch.recent))
        branch.recent = (*branch.recent, gap)[-8:]
        if not shortening:
            branch.stalls = 0
            return
        if branch.stalls == 0:
            branch.streak = earlier
        branch.stalls += 1
        tight = branch.held_back or gap * 10**9 < branch.time - branch.streak
        if branch.stalls >= STALL_LIMIT and tight:
            self._accumulating(branch)

    def _accumulating(self, branch: Branch) -> None:
        """Changes keep arriving closer together than the run resolves. Say so and stop that part."""
        owners = branch.crossed
        sources = self._sources(owners)
        because = (
            f"The comparisons of {', '.join(owners)} changed {branch.stalls} times in a row, each "
            "sooner than those just before it, and the latest within a billionth of the time "
            "they have taken together. If they go on shortening they accumulate at one instant, "
            "and nothing says how the run continues past it. That many changes alone do not "
            "prove that they do."
        )
        needed = (
            "A rule for this boundary, such as a rate that balances there, or what brings the "
            "changes to an end."
        )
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

    def _through(self, reads: Iterable[str], mode: Mode) -> set[str]:
        """What a reading depends on, counting what the balances in force use to recover an unknown."""
        found = set(reads)
        if found.intersection(self.recovered):
            found.update(self.aim_reads)
            for key in mode.balances:
                found.update(self.balances[key].reads)
        return found

    def _straight(self, reads: Iterable[str], mode: Mode) -> bool:
        """Whether what a comparison reads is a straight line in the amounts all the way down.

        An unknown that the balances recover is a straight line in the amounts
        only if every balance in force is one. One chosen by an objective
        bends wherever a different bound starts to limit it.
        """
        if not set(reads).intersection(self.recovered):
            return True
        return not self.aims and all(self.balances[key].affine for key in mode.balances)

    def _tainted(self, branch: Branch, entered: Entered) -> frozenset[str]:
        """Amounts moved on this stretch by a rate that was computed from an approximate value."""
        unsure = set(branch.approx)
        held = entered.mode.held is not None
        if not unsure and not (branch.coarse and held):
            return frozenset()
        tainted: set[str] = set()
        # Every member of one group of pooled claimants is decided by the same facts.
        unsure_group: dict[int, bool] = {}

        def decided_unsurely(key: str) -> bool:
            group = id(self.pooled[key][0]) if key in self.pooled and key not in self.laws else None
            if group is None or group not in unsure_group:
                found = bool(self._through(self._decides(key, entered.snapshot), entered.mode) & unsure)
                if group is None:
                    return found
                unsure_group[group] = found
            return unsure_group[group]

        for key, changes in self.effects.items():
            rate = entered.rates.get(key)
            if rate is None:
                continue
            if branch.coarse and held:
                # A rate held over a numerical step is the method's, not the description's,
                # even when it is held at zero: the amount it would have moved is wrong too.
                tainted.update(target for target, _ in changes)
            elif decided_unsurely(key):
                # This holds for a rate of zero as well: a switch that reads an
                # approximate value may be on the wrong side.
                tainted.update(target for target, _ in changes)
        return frozenset(tainted)

    def _uncertain(self, branch: Branch, owner: str) -> None:
        """An event whose condition was judged on approximate values, or searched for.

        Whether and when it acts is then approximate, and so is each fact it sets.
        """
        if owner in self.event_sets:
            branch.approx.setdefault(f"{owner}.history", branch.time)
            for fact in self.event_sets[owner]:
                branch.approx.setdefault(fact, branch.time)

    def _roots(
        self,
        branch: Branch,
        entered: Entered,
        start: Values,
        slope: Mapping[str, Fraction],
        span: Fraction,
        until: Fraction,
        tainted: frozenset[str],
        integrated: frozenset[str],
    ) -> list[tuple[Fraction, str, bool]]:
        """Where each comparison changes on a stretch of constant rates: offset, owner, exact.

        A comparison that is a straight line in the amounts is solved for
        exactly. Any other is searched, and what it finds is approximate. A
        comparison that reads an amount being integrated is left to the
        integrator.
        """
        mode = entered.mode
        eps = self.epsilon(until)
        moving = {k for k, v in slope.items() if v != 0}
        if not moving:
            return []

        def state(offset: Fraction) -> Values:
            return self.snapshot(_shifted(start, slope, offset), mode)

        probes: tuple[Values, Values, Values] | None = None
        unsure = set(branch.approx) | tainted
        roots: list[tuple[Fraction, str, bool]] = []
        for tracked in self._margins(branch, mode):
            # A raw stock on a constant-slope stretch is already an exact
            # line. Its floor is the stock itself. Use its slope directly,
            # avoiding three whole-cell snapshots just to recover that line.
            key = tracked.owner
            if tracked.floor and key not in self.recovered:
                if key not in moving or key in integrated:
                    continue
                amount = start.get(key)
                if not isinstance(amount, Quantity):
                    continue
                sure = branch.now_exact and key not in unsure
                if not sure:
                    self._uncertain(branch, key)
                rise = slope[key]
                if (amount.value > 0 and rise < 0) or (amount.value < 0 and rise > 0):
                    roots.append((-amount.value / rise, key, sure))
                continue
            reads = self._through(tracked.margin.reads, mode)
            if reads & integrated or not reads & moving:
                continue
            if probes is None:
                probes = state(Fraction(0)), state(eps), state(2 * eps)
            base, one, two = probes
            value = tracked.margin.value
            assert value is not None
            g0, g1, g2 = value(base), value(one), value(two)
            if g0 is None or g1 is None or g2 is None:
                continue
            sure = branch.now_exact and not reads & unsure
            straight = tracked.margin.affine and self._straight(tracked.margin.reads, mode)
            if straight and g2.value - g1.value == g1.value - g0.value:
                if not sure:
                    self._uncertain(branch, tracked.owner)
                rise = (g1.value - g0.value) / eps
                if rise != 0 and g0.value != 0 and -g0.value / rise > 0:
                    roots.append((-g0.value / rise, tracked.owner, sure))
                continue
            self._uncertain(branch, tracked.owner)
            self.used.add("search")
            found = _first_crossing(lambda offset: value(state(offset)), span)
            if found is not None:
                roots.append((found, tracked.owner, False))
        return roots

    def _roots_and_taint(
        self,
        branch: Branch,
        entered: Entered,
        start: Values,
        slope: Mapping[str, Fraction],
        span: Fraction,
        until: Fraction,
        integrated: frozenset[str],
    ) -> tuple[list[tuple[Fraction, str, bool]], frozenset[str]]:
        """Where the comparisons change on this stretch, and which amounts it moves approximately.

        Finding where a comparison changes can show that an event is judged on
        approximate values. What that event sets then switches rates on this
        same stretch, so the two are worked out together until neither changes.
        """
        while True:
            marked = len(branch.approx)
            unsure = set(branch.approx)
            for event in self.events:
                # An event that waits on an approximate fact is approximate from the start of
                # this stretch, and not only from the next instant the run happens to have.
                if event.key not in branch.spent and unsure:
                    if self._hangs_on(event.condition, entered.snapshot, unsure, entered.mode):
                        self._uncertain(branch, event.key)
            tainted = self._tainted(branch, entered)
            roots = self._roots(branch, entered, start, slope, span, until, tainted, integrated)
            if len(branch.approx) == marked:
                return roots, tainted

    def _glide(
        self,
        branch: Branch,
        entered: Entered,
        scheduled: Fraction,
        scheduled_exact: bool,
        until: Fraction,
    ) -> None:
        """Every rate in force is constant. Move exactly to the next change."""
        start = dict(branch.values)
        span = scheduled - branch.time
        roots, tainted = self._roots_and_taint(
            branch, entered, start, entered.slope, span, until, frozenset()
        )
        end_exact = scheduled_exact
        first = min((offset for offset, _, _ in roots), default=None)
        if first is not None and first <= span:
            if first < span:
                end_exact = all(exact for offset, _, exact in roots if offset == first)
            span = first
            branch.crossed = tuple(sorted({owner for offset, owner, _ in roots if offset == first}))
        self._move(branch, entered, start, span, (), end_exact=end_exact, tainted=tainted)

    def _move(
        self,
        branch: Branch,
        entered: Entered,
        start: Values,
        span: Fraction,
        numeric_keys: tuple[str, ...],
        steps: list[tuple[Fraction, dict[str, Fraction]]] | None = None,
        *,
        end_exact: bool,
        tainted: frozenset[str],
    ) -> None:
        """Credit the work earned on one stretch, once, and say what became approximate."""
        t0 = branch.time
        whole = branch.now_exact and end_exact
        for key, rate in entered.slope.items():
            if key in numeric_keys or rate == 0:
                continue
            value = start[key]
            assert isinstance(value, Quantity)
            branch.values[key] = Quantity(value.value + rate * span, value.unit)
            if not whole or key in tainted:
                branch.approx.setdefault(key, t0)  # its duration, or its rate, is approximate
        for key in (*numeric_keys, *sorted(tainted)):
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
                frozenset(branch.blocked),
                entered.curved,
                branch.now_exact,
            )
        )
        branch.time = t0 + span
        branch.now_exact = end_exact

    # ----- a stretch that needs numerical integration ------------------------------

    def slope_function(
        self,
        start: Values,
        linear_slope: Mapping[str, Fraction],
        mode: Mode,
        keys: tuple[str, ...],
        opening_rates: Rates | None = None,
    ) -> tuple[numeric.Slope, Callable[[float, list[float]], Values]]:
        """How fast the integrated amounts change in any state on this stretch.

        At the opening instant itself a comparison can sit exactly on its edge.
        The rates found on entering are the ones in force just after it, so
        with ``opening_rates`` they are used there instead of evaluating on the edge.
        """
        units = {k: _unit(start[k]) for k in keys}
        opening = [float(_number(start[k])) for k in keys]
        first: list[float] | None = None
        if opening_rates is not None:
            at_start, _ = self.slopes(opening_rates)
            first = [float(at_start.get(k, Fraction(0))) for k in keys]

        def state(offset: float, y: list[float]) -> Values:
            values = _shifted(start, linear_slope, Fraction(offset))
            for key, number, opened in zip(keys, y, opening):
                if number != number or number in (float("inf"), float("-inf")):
                    raise _Trouble(f"{key} is no longer finite.")
                # An amount that has not yet moved is read as it was carried, exactly. Its
                # nearest float may lie on the other side of a threshold it sits on.
                values[key] = start[key] if number == opened else Quantity(Fraction(number), units[key])
            return values

        def slope(offset: float, y: list[float]) -> list[float]:
            if first is not None and offset == 0.0 and list(y) == opening:
                return list(first)
            trouble: list[Inconsistent | Unresolved] = []
            snapshot = self.snapshot(state(offset, y), mode, trouble)
            found, unknown = self.slopes(self.rates(snapshot, mode))
            missing = [k for k in unknown if k in keys]
            if missing:
                why = ""
                for met in trouble:  # say why, where the balances are the reason
                    if isinstance(met, Inconsistent):
                        why = f" No values of the unknowns satisfy {', '.join(met.declarations)} together."
                    else:
                        why = f" {met.tried}"
                    break
                raise _Trouble(f"The rate of change of {missing[0]} cannot be evaluated.{why}")
            return [float(found.get(k, Fraction(0))) for k in keys]

        return slope, state

    def _integrate(
        self,
        branch: Branch,
        entered: Entered,
        scheduled: Fraction,
        scheduled_exact: bool,
        until: Fraction,
    ) -> None:
        """A rate reads an amount that is changing. Integrate, and watch every comparison."""
        keys = entered.numeric
        mode = entered.mode
        self.used.add("integration")
        start = dict(branch.values)
        linear_slope = {k: v for k, v in entered.slope.items() if k not in keys}
        slope, state = self.slope_function(start, linear_slope, mode, keys, entered.rates)
        integrated = frozenset(keys)
        tracked = [
            t for t in self._margins(branch, mode) if self._through(t.margin.reads, mode) & integrated
        ]
        for item in tracked:
            self._uncertain(branch, item.owner)

        # A comparison that reads nothing being integrated changes at a time that can be
        # solved for. It ends the stretch exactly, whatever else is being integrated.
        whole = scheduled - branch.time
        end_exact = scheduled_exact
        exact_owners: set[str] = set()
        roots, tainted = self._roots_and_taint(
            branch, entered, start, linear_slope, whole, until, integrated
        )
        first = min((offset for offset, _, _ in roots), default=None)
        if first is not None and first <= whole:
            if first < whole:
                end_exact = all(exact for offset, _, exact in roots if offset == first)
            whole = first
            exact_owners = {owner for offset, owner, _ in roots if offset == first}

        place = {key: i for i, key in enumerate(keys)}

        def margins(offset: float, y: list[float]) -> list[float | None]:
            snapshot = self.snapshot(state(offset, y), mode)
            found: list[float | None] = []
            for item in tracked:
                assert item.margin.value is not None
                value = item.margin.value(snapshot)
                number = None if value is None else float(value.value)
                if item.floor and number is not None and item.owner in place:
                    # An amount within the run's resolution of nothing is at its floor. A
                    # decaying amount therefore reaches zero, and stops driving short steps.
                    if abs(number) <= 1e-3 * self.relative * scales[place[item.owner]]:
                        number = 0.0
                found.append(number)
            return found

        def signs(values: list[float | None]) -> list[int | None]:
            return [None if v is None else (v > 0) - (v < 0) for v in values]

        span = float(whole)
        y = [float(_number(start[k])) for k in keys]
        # The error allowed in an amount is judged against the largest size it has had.
        # Nothing here depends on the unit an amount is written in, or on the horizon.
        scales = [max(branch.scale.get(k, 0.0), abs(v)) for k, v in zip(keys, y)]
        steps: list[tuple[Fraction, dict[str, Fraction]]] = [
            (branch.time, {k: Fraction(v) for k, v in zip(keys, y)})
        ]
        offset = 0.0
        base = pace = span
        creeps = 0
        ended: Fraction | None = None
        pressed = False
        stopped = False
        crossed: set[str] = set()
        strayed: set[str] = set()
        pressing: set[str] = set()
        at_issue: set[int] = set()
        seen: list[list[float]] = []
        before: list[int | None] = []
        spot: tuple[float, list[float], float, list[int]] | None = None

        leaving: set[int] = set()
        grace = 0.0

        def moved(index: int, was: int | None, now: int | None, at: float) -> bool:
            """Whether a comparison has changed. An amount leaving its floor upward has not."""
            if was == now:
                return False
            if index in leaving and (now == 0 or at <= grace):
                # The stretch opened on this comparison's edge, heading for one side. Until
                # the amounts have moved off the edge a float cannot show which side it is.
                return False
            return not (tracked[index].floor and now == 1)

        def changes(at: float, values: list[float]) -> list[int]:
            found = signs(margins(at, values))
            return [i for i, (was, now) in enumerate(zip(before, found)) if moved(i, was, now, at)]

        def watched(at: float, values: list[float]) -> list[float]:
            """The slope, noting any comparison that differs at a point the method tries."""
            for index in changes(at, values):
                strayed.add(tracked[index].owner)
                at_issue.add(index)
            found = slope(at, values)
            seen.append(found)
            return found

        def frozen(reach: float) -> bool:
            """Whether a move this short shifts nothing a float can show in the comparisons at issue.

            A shorter step would then leave them where they are, and the amounts
            they read would stop moving while time went on. The step in hand is
            already as close as floats can come.
            """
            here = margins(offset, y)
            there = margins(offset + reach, [v + reach * d for v, d in zip(y, seen[0])])
            return all(here[i] == there[i] for i in at_issue)

        def differing(at: float, values: list[float]) -> set[str]:
            return {tracked[index].owner for index in changes(at, values)}

        def same_side(at: float, values: list[float]) -> bool:
            """Whether every comparison reads here as it did when the stretch opened."""
            return all(
                was == now or (item.floor and now == 1)
                for item, was, now in zip(tracked, before, signs(margins(at, values)))
            )

        def risen(at: float, values: list[float]) -> None:
            """Note each amount that has left its floor, so that its return is seen."""
            found = signs(margins(at, values))
            for i, (item, now) in enumerate(zip(tracked, found)):
                if item.floor and before[i] == 0 and now == 1:
                    before[i] = 1
            leaving.difference_update({i for i in leaving if found[i] == before[i]})

        def floors(values: list[float]) -> list[float]:
            """The size below which each amount counts as nothing: a part in 10¹² of its largest."""
            return [1e-3 * self.relative * max(m, abs(v)) for m, v in zip(scales, values)]

        jitter = [0.0] * len(keys)

        def shaken(at: float, values: list[float], rates: list[float]) -> list[float]:
            """How far each rate moves when the amounts it reads move by a rounding error.

            An amount close to nothing, fed by the difference of two large rates,
            cannot be followed more finely than that difference is known. Without
            this the method would shorten its steps without end to chase the noise.
            """
            worst = [0.0] * len(values)
            for bit in range((len(values) - 1).bit_length() + 1):
                nudged = [
                    v * (1 + (2**-49 if (i >> bit) & 1 == 0 else -(2**-49)))
                    for i, v in enumerate(values)
                ]
                try:
                    if not same_side(at, nudged):
                        # A comparison that changes is no rounding error. Counting the jump
                        # in its rate as one would switch the error control off.
                        continue
                    moved_to = slope(at, nudged)
                except (_Trouble, OverflowError, ZeroDivisionError):
                    continue
                worst = [max(w, abs(m - r)) for w, m, r in zip(worst, moved_to, rates)]
            return worst

        try:
            # The time in which an amount changes by its own size sets what "very short"
            # means here: the shortest step, and the side of each comparison just after
            # the opening instant.
            opening_rates = slope(0.0, y)
            base = pace = min(span, _timescale(scales, opening_rates))
            grace = self.relative * base
            accepted = 0
            just_after, _ = numeric.step(slope, 0.0, y, 1e-13 * base)
            before = signs(margins(1e-13 * base, just_after))
            # Which side of a comparison the amounts head for is known exactly from the laws
            # in force. A float step this short may not move an amount at all.
            ahead = self.snapshot(_shifted(start, entered.slope, self.epsilon(until)), mode)
            opened = signs(margins(0.0, y))
            for i, item in enumerate(tracked):
                if item.floor:
                    continue
                assert item.margin.value is not None
                value = item.margin.value(ahead)
                if value is not None and value.value != 0:
                    before[i] = (value.value > 0) - (value.value < 0)
                if before[i] and opened[i] != before[i]:
                    leaving.add(i)
            jitter = shaken(0.0, y, opening_rates)
            h = min(span / 16, base / 4)
            for _ in range(STEP_LIMIT):
                if offset >= span:
                    break
                shortest = 1e-13 * max(offset, base)
                # A step this short may cross a comparison: a rate that jumps there is then
                # integrated across for too short a time to matter.
                crossing = max(shortest, self.relative * min(span, pace))
                h = min(h, span - offset)
                last = offset + h >= span
                reached = span if last else offset + h
                strayed.clear()
                at_issue.clear()
                seen.clear()
                try:
                    new, estimate = numeric.step(watched, offset, y, h)
                    at_issue.update(changes(reached, new))
                    changed = {tracked[index].owner for index in changes(reached, new)}
                except (_Trouble, OverflowError, ZeroDivisionError) as trouble:
                    # A point the method tried lies where a rate cannot be evaluated, or
                    # has run away. A shorter step may stay clear of it.
                    if h <= shortest:
                        raise _Trouble(
                            str(trouble) if isinstance(trouble, _Trouble) else "A rate is no longer finite."
                        ) from None
                    h = h / 4
                    continue
                if (changed or strayed) and h > crossing and not frozen(h / 2):
                    # A comparison differs at the end of this step, or at a point the method
                    # tried on the way. A rate may jump there, so the step is not trusted.
                    # Approach with shorter steps, each wholly on this side.
                    h = h / 2
                    continue
                if changed or strayed:
                    # The step is now so short that the amounts move in a straight line across
                    # it. Follow the laws of this side alone, which a step that straddles the
                    # comparison does not, and find the shortest move at whose end the
                    # comparison differs. Stop there, a hair past it. A step that straddles
                    # it can be pulled back by the rates of the far side, and never arrive.
                    lead = seen[0]

                    def along(reach: float, lead: list[float] = lead, y: list[float] = y) -> list[float]:
                        return [v + reach * d for v, d in zip(y, lead)]

                    changed = differing(reached, along(h))
                    if not changed:
                        # The laws of this side do not reach the comparison within the step.
                        new, estimate = along(h), [0.0] * len(y)
                if changed:
                    low, high, far, near = 0.0, h, along(h), list(y)
                    while high - low > shortest:
                        middle = (low + high) / 2
                        trial = along(middle)
                        differs = differing(offset + middle, trial)
                        if differs:
                            high, far, changed = middle, trial, differs
                        else:
                            low, near = middle, trial
                    spot = (offset + low, near, high - low, changes(offset + high, far))
                    offset, y = (span if last and high == h else offset + high), far
                    crossed = changed
                    ended = branch.time + Fraction(offset)
                    break
                pressing |= strayed
                # An amount that is not nothing is followed to the tolerance, however far it
                # has fallen from its largest size.
                allowed = [self.relative * f + 4 * h * z for f, z in zip(floors(new), jitter)]
                err = numeric.error(y, new, estimate, self.relative, allowed)
                if err > 1.0 and h > shortest:
                    h = max(shortest, numeric.next_step(h, err))
                    continue
                if h > crossing and self._turns(margins, offset, y, reached, new, h, seen, before):
                    # A comparison turns toward zero and away again inside this step, and
                    # may change and change back between its two ends. Look closer.
                    h = h / 2
                    continue
                offset, y = reached, new
                scales = [max(m, abs(v)) for m, v in zip(scales, y)]
                if 0 in before or leaving:
                    risen(offset, y)
                if len(seen) >= 7:
                    pace = _timescale(scales, seen[6])
                    accepted += 1
                    if accepted % 8 == 0:
                        jitter = shaken(offset, y, seen[6])
                at = branch.time + whole if last else branch.time + Fraction(offset)
                steps.append((at, dict(zip(keys, map(Fraction, y)))))
                if h > crossing:
                    creeps = 0
                    pressing.clear()
                else:
                    # Steps this short are forced by a comparison close by. A slow crossing
                    # passes it within a few of them. If none does, the other side is
                    # pushing back, and the stretch ends pressed against the comparison.
                    creeps += 1
                    if creeps > CREEP_LIMIT and pressing and not last:
                        crossed = set(pressing)
                        pressed = True
                        ended = branch.time + Fraction(offset)
                        break
                h = numeric.next_step(h, err)
            else:
                stopped = True
                because = (
                    f"{STEP_LIMIT} numerical steps did not reach the next change. That limit alone "
                    "proves nothing about the description. The method takes many short steps "
                    "where one rate is far faster than the rest, or where the run is very long "
                    "beside its fastest change."
                )
                needed = "A longer limit, a shorter run, or a coarser tolerance."
                branch.report(
                    Diagnostic(
                        "effort-limit",
                        Severity.OPEN,
                        keys,
                        f"How do {', '.join(keys)} continue?",
                        because,
                        needed,
                        at=self.quantity(branch.time + Fraction(offset)),
                    )
                )
                for key in keys:
                    self.lose(branch, key, because, needed)
        except _Trouble as trouble:
            stopped = True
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
        end = branch.time + whole
        # Two changes closer than this cannot be told apart at the run's tolerance.
        window = self.relative * min(span, pace)

        def others_within(reach: float) -> None:
            """Take in every comparison that changes within the run's resolution of this instant.

            The engine cannot tell which came first, so they are settled together, on
            the state in which all of them have changed.
            """
            nonlocal y, crossed
            try:
                ahead, _ = numeric.step(slope, offset, y, reach)
                more = differing(offset + reach, ahead)
            except (_Trouble, OverflowError, ZeroDivisionError):
                return
            if more - crossed:
                y, crossed = ahead, crossed | more

        if stopped:
            end, end_exact, exact_owners = branch.time + Fraction(offset), False, set()
        elif ended is None:
            # A fixed time was reached. A comparison that changes just after it is a tie.
            others_within(window)
        elif pressed:
            end, end_exact, exact_owners = ended, False, set()
        else:
            if span - offset <= window:
                crossed |= exact_owners  # within the run's resolution of the fixed time
            else:
                end, end_exact, exact_owners = ended, False, set()
            others_within(window)
        if crossed:
            # An amount whose own floor was reached is empty. The located value is within
            # the run's resolution of zero, and is recorded as zero.
            reach = 1e6 if pressed else 10.0
            y = [
                0.0 if k in crossed and k in self.floored and (v <= 0 or abs(v) <= reach * a) else v
                for k, v, a in zip(keys, y, floors(y))
            ]
        if ended is not None or stopped or crossed:
            final = (end, dict(zip(keys, map(Fraction, y))))
            if steps[-1][0] == end and len(steps) > 1:
                steps[-1] = final
            else:
                steps.append(final)
        branch.held_back = pressed
        branch.crossed = tuple(sorted(crossed | exact_owners))
        if spot is not None and not stopped and not pressed:
            near_offset, near, reach, indices = spot
            try:
                before_it = state(near_offset, near)
                branch.located = Located(
                    tuple(
                        (self.tracked.index(tracked[i]), sign)
                        for i in indices
                        if (sign := before[i])
                    ),
                    before_it,
                    mode,
                    self.rates(self.snapshot(before_it, mode), mode),
                    Fraction(reach),
                )
            except (_Trouble, OverflowError, ZeroDivisionError):
                branch.located = None
        for key, size in zip(keys, scales):
            branch.scale[key] = size
        for key, number in zip(keys, y):
            if key in branch.values:
                branch.values[key] = Quantity(Fraction(number), _unit(start[key]))
        self._move(
            branch, entered, start, end - branch.time, keys, steps, end_exact=end_exact, tainted=tainted
        )

    def _turns(
        self,
        margins: Callable[[float, list[float]], list[float | None]],
        offset: float,
        y: list[float],
        reached: float,
        new: list[float],
        h: float,
        slopes: list[list[float]],
        before: list[int | None],
    ) -> bool:
        """Whether a comparison may change and change back between the two ends of a step.

        Both ends are on the same side. If the margin heads toward zero at the
        start and away at the end, it turns in between. A cubic through the two
        ends and their slopes says how far it gets.
        """
        if not before or len(slopes) < 7:
            return False
        short = h * 1e-6
        at_start, at_end = margins(offset, y), margins(reached, new)
        ahead = margins(offset + short, [v + short * d for v, d in zip(y, slopes[0])])
        beyond = margins(reached + short, [v + short * d for v, d in zip(new, slopes[6])])
        for sign, g0, g1, a, b in zip(before, at_start, at_end, ahead, beyond):
            if not sign or g0 is None or g1 is None or a is None or b is None:
                continue
            d0, d1 = (a - g0) / short, (b - g1) / short
            if not (sign * d0 < 0 < sign * d1):
                continue
            c2 = (3 * (g1 - g0) / h - 2 * d0 - d1) / h
            c3 = (d0 + d1 - 2 * (g1 - g0) / h) / (h * h)
            # The turning points are the roots of d0 + 2 c2 s + 3 c3 s² inside the step.
            turning: list[float] = []
            if abs(c3) < 1e-300:
                if c2 != 0:
                    turning.append(-d0 / (2 * c2))
            else:
                inside = 4 * c2 * c2 - 12 * c3 * d0
                if inside >= 0:
                    root = inside**0.5
                    turning += [(-2 * c2 + root) / (6 * c3), (-2 * c2 - root) / (6 * c3)]
            for s_ in turning:
                if 0 < s_ < h and sign * (g0 + d0 * s_ + c2 * s_ * s_ + c3 * s_**3) <= 0:
                    return True
        return False

    # ----- one whole run -----------------------------------------------------------

    def execute(self, opening: Branch, until: Fraction) -> list[Branch]:
        """Advance from an opening to the horizon. Returns every history that remains possible."""
        finished: list[Branch] = []
        pending = [opening]
        while pending:
            branch = pending.pop(0)
            if branch.stopped:
                self._close(branch, None)
                finished.append(branch)
                continue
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
            Segment(
                branch.time,
                branch.time,
                dict(branch.values),
                {},
                mode,
                rates,
                exact_start=branch.now_exact,  # a history can end at a time that was located
            )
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


def _timescale(scales: Sequence[float], slopes: Sequence[float]) -> float:
    """The shortest time in which an amount changes by its own size. Infinite if none moves."""
    found = [size / abs(rate) for size, rate in zip(scales, slopes) if rate != 0 and size > 0]
    return min(found, default=float("inf"))


def _first_crossing(
    margin: Callable[[Fraction], Quantity | None], span: Fraction
) -> Fraction | None:
    """Where a margin that is not a straight line first changes sign, within a stretch.

    The margin is sampled at ``SEARCH_POINTS`` points. A change of sign between two of them
    is located. So is a turn toward zero and back that the samples reveal. An
    excursion narrower than the spacing that shows no turn can still be missed.
    """

    def at(offset: float) -> float | None:
        value = margin(Fraction(offset))
        return None if value is None else float(value.value)

    length = float(span)
    pieces = SEARCH_POINTS
    points = [length * i / pieces for i in range(pieces + 1)]
    points[0] = length / (pieces * 2**20)
    values = [at(point) for point in points]
    first = values[0]
    if first is None:
        return None
    # The side at the start can be the edge itself: a function that is flat at its
    # threshold for a while. Leaving the edge is a change like any other.
    side = (first > 0) - (first < 0)

    def differs(found: float | None) -> bool:
        return found is None or ((found > 0) - (found < 0)) != side

    def located(low: float, high: float) -> Fraction:
        for _ in range(60):
            middle = (low + high) / 2
            if differs(at(middle)):
                high = middle
            else:
                low = middle
        return Fraction(high)

    for i in range(1, pieces + 1):
        now = values[i]
        if now is None:
            return None
        if differs(now):
            return located(points[i - 1], points[i])
        earlier, later = values[i - 1], values[i + 1] if i < pieces else None
        if side == 0 or earlier is None or later is None:
            continue
        if not (side * now <= side * earlier and side * now <= side * later):
            continue
        low, high = points[i - 1], points[i + 1]
        for _ in range(60):
            one, two = low + (high - low) / 3, high - (high - low) / 3
            a, b = at(one), at(two)
            if a is None or b is None:
                break
            if side * a <= side * b:
                high = two
            else:
                low = one
        nearest = (low + high) / 2
        if differs(at(nearest)):
            return located(points[i - 1], nearest)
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

"""Compose contributions, check what follows from the declarations, and describe a run.

Three kinds of finding are kept apart.

``ERROR``
    The description is malformed. A name is unbound, a fact has two owners, a
    contribution reads what another keeps private, or units disagree.
``UNSUPPORTED``
    A declared reader or a requested observation cannot be served by what is
    published. The finding names who lost which answer.
``OPEN``
    The description is well formed, but a unique history needs one more
    decision or fact. A missing value stays missing.

The checks here read declarations and one supplied state. :meth:`Run.execute`
hands the run to the engine in :mod:`cellmodel.engine`, which advances time.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field, fields, is_dataclass, replace
from enum import Enum
from fractions import Fraction
from functools import wraps
from typing import TYPE_CHECKING, Protocol, overload

from cellmodel import linear
from cellmodel.description import (
    EXTERNAL,
    BoundaryDecl,
    Contribution,
    ControlDecl,
    Coverage,
    DeriveDecl,
    Discrete,
    EitherOrder,
    EventDecl,
    ExtentDecl,
    FactDecl,
    FactKind,
    FlowDecl,
    Form,
    JointRule,
    Nothing,
    OpenDecl,
    ParameterDecl,
    Priority,
    ObjectiveDecl,
    RelationDecl,
    Value,
    ShareDecl,
    SignalDecl,
    StartValue,
    SubjectDecl,
    SupplyDecl,
    Unknown,
)
from cellmodel.expr import Amount, Direct
from cellmodel.answers import Answer, Inapplicable, Inconsistent, Known, Unresolved
from cellmodel.evidence import (
    Claim, Evidence, EvidenceMatch, Product, Qualification, Relation, _individual, _lookup,
)
from cellmodel.units import Number, Quantity, Unit, exact, per_time

if TYPE_CHECKING:
    from cellmodel.result import Result, Saved


class CompositionError(ValueError):
    """The contributions cannot be put side by side at all."""


class BalanceUnavailable(ValueError):
    """A balance or its condition could not be evaluated in this state."""

    def __init__(
        self, message: str, reads: tuple[str, ...], snapshot: Mapping[str, StartValue]
    ) -> None:
        super().__init__(message)
        self.missing = tuple(k for k in reads if k not in snapshot or isinstance(snapshot[k], Unknown))


class ExecutionUnavailable(NotImplementedError):
    """A run was asked to execute in a way the engine does not implement, such as with no clock."""


class ExecutionRefused(ValueError):
    """The description is malformed, so no history follows from it. The findings say why."""

    def __init__(self, label: str, findings: tuple[Diagnostic, ...]) -> None:
        self.label = label
        self.findings = findings
        listed = "\n\n".join(d.render() for d in findings)
        super().__init__(f"Run {label!r} was not executed.\n\n{listed}")


class Severity(Enum):
    ERROR = "error"
    UNSUPPORTED = "unsupported"
    OPEN = "open"


_ORDER = {Severity.ERROR: 0, Severity.UNSUPPORTED: 1, Severity.OPEN: 2}


@dataclass(frozen=True)
class Diagnostic:
    """One finding, written so the next author knows what to supply."""

    code: str
    severity: Severity
    where: tuple[str, ...]
    question: str
    because: str
    needed: str
    still_known: tuple[str, ...] = ()
    at: Quantity | None = None
    """The instant execution met the finding. A finding from the declarations alone has none."""

    def render(self) -> str:
        lines = [f"{self.severity.value:<12}  {self.code}"]
        if self.at is not None:
            lines.append(f"{'at':<12}  {self.at}")
        lines += [
            f"{'question':<12}  {self.question}",
            f"{'because':<12}  {self.because}",
            f"{'needed':<12}  {self.needed}",
        ]
        if self.still_known:
            lines.append(f"{'still known':<12}  {', '.join(self.still_known)}")
        return "\n".join(lines)


@dataclass(frozen=True)
class Read:
    """One declaration reads one fact."""

    reader: str
    via: str
    fact: str
    use: str


@dataclass(frozen=True)
class Dependency:
    """A reader relies on a fact, its owner and everything that can change it."""

    reader: str
    via: str
    fact: str
    owner: str
    changed_by: tuple[str, ...]


class HasKey(Protocol):
    @property
    def key(self) -> str: ...


class Describable(Protocol):
    """Anything an author wrote that can say what it declared."""

    def describe(self) -> Contribution: ...


Part = Contribution | Describable


def _contribution(part: Part) -> Contribution:
    return part if isinstance(part, Contribution) else part.describe()


KeyLike = str | HasKey


class Settings(Protocol):
    """Quantities keyed by declared objects or plain keys. Any ``dict`` of them qualifies."""

    def items(self) -> Iterable[tuple[KeyLike, Quantity]]: ...


class Supplied(Protocol):
    """Values keyed by declared objects or plain keys. Any ``dict`` of them qualifies.

    ``Mapping`` is invariant in its key type, so a ``dict[Stock, Quantity]``
    held in a variable would not be accepted where the keys may also be
    strings. Only ``items`` is needed, and that is covariant.
    """

    def items(self) -> Iterable[tuple[KeyLike, StartValue | HasKey]]: ...


def key_of(thing: KeyLike) -> str:
    return thing if isinstance(thing, str) else thing.key


def _show(value: object) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value) if not isinstance(value, Nothing) else "nothing"


def _once[M, V](method: Callable[[M], V]) -> Callable[[M], V]:
    """Work out a view of a model's contributions once and keep it with the model.

    The contributions never change, so neither does the view. A cell of ten
    thousand contributions asks for these views inside its loops. A caller
    reads what it is given and does not change it.
    """
    name = method.__name__

    @wraps(method)
    def kept(self: M) -> V:
        views: dict[str, V] = vars(self).setdefault("_views", {})
        if name not in views:
            views[name] = method(self)
        return views[name]

    return kept


@dataclass(frozen=True)
class Model:
    """Contributions side by side, with any rules they agreed jointly."""

    contributions: tuple[Contribution, ...]
    rules: tuple[JointRule, ...] = ()

    # ----- lookup -------------------------------------------------------

    def contribution(self, name: str) -> Contribution:
        for c in self.contributions:
            if c.name == name:
                return c
        raise KeyError(name)

    @_once
    def subjects(self) -> dict[str, SubjectDecl]:
        return {s.key: s for c in self.contributions for s in c.subjects}

    @_once
    def facts(self) -> dict[str, FactDecl]:
        found: dict[str, FactDecl] = {}
        for c in self.contributions:
            for f in c.facts:
                found.setdefault(f.key, f)
        return found

    @_once
    def events(self) -> dict[str, EventDecl]:
        return {e.key: e for c in self.contributions for e in c.events}

    @_once
    def flows(self) -> dict[str, FlowDecl]:
        return {f.key: f for c in self.contributions for f in c.flows}

    @_once
    def parameters(self) -> dict[str, ParameterDecl]:
        return {p.key: p for c in self.contributions for p in c.parameters}

    @_once
    def supplies(self) -> tuple[SupplyDecl, ...]:
        return tuple(s for c in self.contributions for s in c.supplies)

    @_once
    def records(self) -> frozenset[str]:
        return frozenset(r for c in self.contributions for r in c.records)

    @_once
    def open_questions(self) -> tuple[OpenDecl, ...]:
        return tuple(o for c in self.contributions for o in c.opens)

    @_once
    def signals(self) -> dict[str, SignalDecl]:
        return {s.fact: s for c in self.contributions for s in c.signals}

    @_once
    def controls(self) -> dict[str, ControlDecl]:
        return {k.key: k for c in self.contributions for k in c.controls}

    @_once
    def shares(self) -> dict[str, ShareDecl]:
        return {s.key: s for c in self.contributions for s in c.shares}

    @_once
    def extents(self) -> dict[str, ExtentDecl]:
        return {e.key: e for c in self.contributions for e in c.extents}

    @_once
    def relations(self) -> dict[str, RelationDecl]:
        return {r.key: r for c in self.contributions for r in c.relations}

    @_once
    def objectives(self) -> dict[str, ObjectiveDecl]:
        return {o.key: o for c in self.contributions for o in c.objectives}

    @_once
    def derives(self) -> dict[str, DeriveDecl]:
        return {d.key: d for c in self.contributions for d in c.derives}

    @_once
    def boundaries(self) -> dict[str, BoundaryDecl]:
        return {b.key: b for c in self.contributions for b in c.boundaries}

    @_once
    def claims(self) -> tuple[Claim, ...]:
        return tuple(k for c in self.contributions for k in c.claims)

    @overload
    def evidence_for(
        self, subject: Product, relation: Relation, *,
        context: Iterable[Qualification] = (), recorded: Iterable[Qualification] = (),
    ) -> EvidenceMatch: ...

    @overload
    def evidence_for(
        self, subject: KeyLike, relation: Relation, *,
        context: Iterable[Qualification] = (), recorded: Iterable[Qualification] = (),
    ) -> EvidenceMatch | Unknown: ...

    def evidence_for(
        self,
        subject: Product | KeyLike,
        relation: Relation,
        *,
        context: Iterable[Qualification] = (),
        recorded: Iterable[Qualification] = (),
    ) -> EvidenceMatch | Unknown:
        """Look up a form or a declared copy across all contributions.

        A copy contributes its exact form and its identity to the context.
        Use recorded=(on_copy(key),) to require a report about that individual.
        An unbound copy has no form to look up, even if a ledger has a row
        whose product form was left blank.
        """
        context = tuple(context)
        if isinstance(subject, Product):
            individual = _individual(context)
            if individual is None:
                return _lookup(self.contributions, subject, relation, context, recorded)
            key = individual
        else:
            key = key_of(subject)
        matches = [s for c in self.contributions for s in c.subjects if s.key == key]
        if not matches:
            raise KeyError(key)
        if len(matches) > 1:
            raise CompositionError(f"More than one subject is named {key}.")
        form = matches[0].form
        if isinstance(subject, Product) and subject != form:
            raise ValueError(f"{key} is not bound to the requested product form.")
        if form is None:
            return Unknown(f"{key} has no product binding.", "Supply the copy's form.")
        return _lookup(self.contributions, form, relation, context, recorded, copy=key)

    def supported(
        self, relation: Relation, *, context: Iterable[Qualification] = ()
    ) -> tuple[str, ...]:
        """Which declared copies have affirmative support for ``relation`` in this context.

        A copy qualifies through the exact form the run bound it to. Support is
        grounds for a rule. It is not a contact, an activity or a count.
        When the context names an individual, only that copy can qualify.
        """
        context = tuple(context)
        individual = _individual(context)
        if individual is not None:
            if individual not in self.subjects():
                return ()
            match = self.evidence_for(individual, relation, context=context)
            return (individual,) if isinstance(match, EvidenceMatch) and match.affirmed else ()
        ledger = Evidence("model", self.claims())
        return tuple(
            key
            for key, subject in sorted(self.subjects().items())
            if subject.form is not None
            and ledger.affirmed(relation, among=[subject.form], context=context)
        )

    # ----- who reads and who changes -----------------------------------

    @_once
    def reads(self) -> tuple[Read, ...]:
        found: list[Read] = []
        for e in self.events().values():
            found += [Read(e.owner, e.key, f, "condition") for f in e.condition.reads]
        for fl in self.flows().values():
            found += [Read(fl.owner, fl.key, f, "rate") for f in fl.rate.reads]
        for x in self.extents().values():
            found += [Read(x.owner, x.key, f, "rate") for f in x.rate.reads]
        for k in self.controls().values():
            found += [Read(k.owner, k.key, f, "control") for f in k.rate.reads]
        for s in self.shares().values():
            found += [Read(s.owner, s.key, f, "capacity") for f in s.capacity.reads]
        for r in self.relations().values():
            found += [Read(r.owner, r.key, f, "relation") for f in r.reads]
        for o in self.objectives().values():
            found += [Read(o.owner, o.key, f, "relation") for f in o.reads]
        for d in self.derives().values():
            found += [Read(d.owner, d.key, f, "derive") for f in d.reads]
        return tuple(found)

    @_once
    def _changers(self) -> dict[str, tuple[str, ...]]:
        """For each fact, every declaration that can change it."""
        found: dict[str, list[str]] = {}
        for e in self.events().values():
            for fact in {a.fact for a in e.sets}:
                found.setdefault(fact, []).append(e.key)
        for f in self.flows().values():
            for fact in {f.source, f.target}:
                found.setdefault(fact, []).append(f.key)
        for x in self.extents().values():
            for fact in {c.fact for c in x.changes}:
                found.setdefault(fact, []).append(x.key)
        for r in self.relations().values():
            if r.of is not None:
                found.setdefault(r.of, []).append(r.key)
        for fact in self.signals():
            found.setdefault(fact, []).append(fact)
        return {fact: tuple(sorted(keys)) for fact, keys in found.items()}

    def changed_by(self, fact: str) -> tuple[str, ...]:
        """Every declaration that can change ``fact``."""
        return self._changers().get(fact, ())

    @_once
    def _supplied(self) -> frozenset[str]:
        return frozenset(s.fact for s in self.supplies())

    def coverage(self, fact: str) -> Coverage:
        if fact in self._supplied():
            return Coverage.ENDPOINT
        return Coverage.TRAJECTORY

    @_once
    def dependencies(self) -> tuple[Dependency, ...]:
        facts = self.facts()
        return tuple(
            Dependency(r.reader, r.via, r.fact, facts[r.fact].owner, self.changed_by(r.fact))
            for r in self.reads()
            if r.fact in facts
        )

    def depends_on(self, name: str) -> frozenset[str]:
        """The other contributions ``name`` relies on, through any fact it reads."""
        providers: set[str] = set()
        for d in self.dependencies():
            if d.reader != name:
                continue
            providers.add(d.owner)
            providers.update(key.split(".")[0] for key in d.changed_by)
        return frozenset(providers - {name})

    def reads_of(self, name: str) -> frozenset[str]:
        return frozenset(r.fact for r in self.reads() if r.reader == name)

    # ----- change the composition --------------------------------------

    def with_rules(self, *rules: JointRule) -> Model:
        return Model(self.contributions, tuple(sorted({*self.rules, *rules}, key=repr)))

    def replacing(self, retire: str, by: Part) -> Model:
        """Retire one named contribution and put another in its place."""
        self.contribution(retire)
        kept = [c for c in self.contributions if c.name != retire]
        return compose(*kept, by, rules=self.rules)

    # ----- checks that need the composed model --------------------------

    def check(self) -> tuple[Diagnostic, ...]:
        found = [
            *self._check_names(),
            *self._check_reads(),
            *self._check_writes(),
            *self._check_units(),
            *self._check_coverage(),
            *self._check_promises(),
            *self._check_rules(),
            *self._check_controls(),
            *self._check_sharing(),
            *self._check_objectives(),
            *self._check_same_instant(),
        ]
        return _sorted(found)

    def _check_names(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        owners: dict[str, str] = {}
        subjects = self.subjects()
        for c in self.contributions:
            for f in c.facts:
                first = owners.setdefault(f.key, c.name)
                if first != c.name:
                    found.append(
                        Diagnostic(
                            "two-owners",
                            Severity.ERROR,
                            (f.key, first, c.name),
                            f"Who owns {f.key}?",
                            f"{first} and {c.name} both declare it.",
                            "One owner. The other reads it or contributes transfers.",
                        )
                    )
                if f.subject and f.subject not in subjects:
                    found.append(
                        Diagnostic(
                            "unknown-subject",
                            Severity.ERROR,
                            (f.key,),
                            f"What does {f.subject} refer to?",
                            f"{c.name} declares {f.key}, and no contribution declares {f.subject}.",
                            f"A declaration of {f.subject}.",
                        )
                    )
        return found

    def _check_reads(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        facts = self.facts()
        for r in self.reads():
            fact = facts.get(r.fact)
            if fact is None:
                found.append(
                    Diagnostic(
                        "unbound-read",
                        Severity.ERROR,
                        (r.via, r.fact),
                        f"What does {r.via} read?",
                        f"No contribution declares {r.fact}.",
                        "A provider for that fact, or a corrected name.",
                    )
                )
            elif fact.owner != r.reader and not fact.published:
                found.append(
                    Diagnostic(
                        "reads-private",
                        Severity.ERROR,
                        (r.via, r.fact),
                        f"May {r.via} rely on {r.fact}?",
                        f"{fact.owner} owns {r.fact} and does not publish it.",
                        f"A fact {fact.owner} publishes, or a request that it publish this one.",
                    )
                )
        return found

    def _check_writes(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        facts = self.facts()
        for e in self.events().values():
            for a in e.sets:
                fact = facts.get(a.fact)
                if fact is None:
                    found.append(_unbound(e.key, a.fact, "set"))
                elif fact.owner != e.owner:
                    found.append(
                        Diagnostic(
                            "not-owner",
                            Severity.ERROR,
                            (e.key, a.fact),
                            f"May {e.key} set {a.fact}?",
                            f"{fact.owner} owns it.",
                            "A joint rule with the owner, or a fact of its own.",
                        )
                    )
                elif not _fits(fact, a.value):
                    found.append(
                        Diagnostic(
                            "wrong-value",
                            Severity.ERROR,
                            (e.key, a.fact),
                            f"Can {a.fact} be {_show(a.value)}?",
                            f"It is declared as {fact.kind.value}.",
                            "A value the fact allows.",
                        )
                    )
        for fl in self.flows().values():
            for end in (fl.source, fl.target):
                if end.startswith(EXTERNAL):
                    continue
                fact = facts.get(end)
                if fact is None:
                    found.append(_unbound(fl.key, end, "transfer"))
                elif fact.kind is not FactKind.AMOUNT:
                    found.append(
                        Diagnostic(
                            "not-an-amount",
                            Severity.ERROR,
                            (fl.key, end),
                            f"Can {fl.key} move material through {end}?",
                            f"It is declared as {fact.kind.value}.",
                            "An amount at each end of the transfer.",
                        )
                    )
                elif fact.owner != fl.owner and not fact.published:
                    found.append(
                        Diagnostic(
                            "reads-private",
                            Severity.ERROR,
                            (fl.key, end),
                            f"May {fl.key} transfer through {end}?",
                            f"{fact.owner} owns {end} and does not publish it.",
                            "A published amount.",
                        )
                    )
        return found

    def _check_units(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        facts = self.facts()
        for fl in self.flows().values():
            ends = [facts[e] for e in (fl.source, fl.target) if e in facts]
            units = {e.unit for e in ends if e.unit is not None}
            if not units or len(units) != len({e.unit for e in ends}):
                continue
            if len(units) > 1 or not all(per_time(u, fl.rate.unit) for u in units):
                found.append(
                    Diagnostic(
                        "unit-mismatch",
                        Severity.ERROR,
                        (fl.key,),
                        f"How much does {fl.key} move per unit of time?",
                        f"The rate is in {fl.rate.unit}. The amounts are in "
                        f"{' and '.join(str(e.unit) for e in ends)}.",
                        "A rate that is the amount's unit divided by a unit of time, "
                        "between amounts in one unit.",
                    )
                )
        for k in self.controls().values():
            target = self._governed().get(k.target)
            if target is not None and target.rate.unit != k.rate.unit:
                found.append(
                    Diagnostic(
                        "unit-mismatch",
                        Severity.ERROR,
                        (k.key, k.target),
                        f"What rate does {k.key} give {k.target}?",
                        f"The replacement is in {k.rate.unit}. The flow's rate is in {target.rate.unit}.",
                        "A replacement in the unit of the rate it replaces.",
                    )
                )
        return found

    def _check_controls(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        targets = self._governed()
        by_target: dict[str, list[str]] = {}
        for k in self.controls().values():
            if k.target not in targets:
                found.append(_unbound(k.key, k.target, "controlled flow"))
            by_target.setdefault(k.target, []).append(k.key)
        for target, keys in by_target.items():
            if len(keys) > 1:
                found.append(
                    Diagnostic(
                        "unsettled-control",
                        Severity.OPEN,
                        (target, *sorted(keys)),
                        f"Which replacement of the rate of {target} applies?",
                        f"{' and '.join(sorted(keys))} each replace its effective rate.",
                        "An order in which they apply, or one common function.",
                    )
                )
        return found

    def effects(self, of: KeyLike, extent: Quantity) -> dict[str, Quantity]:
        """What a completed extent of one flow or cycle changes. Apply it once.

        This is arithmetic on the declaration. It says what follows if that
        much work is accepted. It does not say how much work was done.
        """
        key = key_of(of)
        facts = self.facts()
        if key in self.flows():
            fl = self.flows()[key]
            pairs = [(fl.source, Fraction(-1)), (fl.target, Fraction(1))]
        else:
            pairs = [(c.fact, c.per_unit) for c in self.extents()[key].changes]
        changed: dict[str, Quantity] = {}
        for fact, per_unit in pairs:
            if fact not in facts:
                continue
            delta = Quantity(extent.value * per_unit, extent.unit)
            changed[fact] = changed[fact] + delta if fact in changed else delta
        return changed

    def crossing_charge(self, boundary: str) -> dict[str, Fraction]:
        """Net positive charge carried outward across a boundary, for each unit of each extent.

        It is derived from the declared moves and the charge of what moves. An
        electrical reader uses it. It cannot spend the ions again.
        """
        surface, facts = self.boundaries()[boundary], self.facts()
        moves: dict[str, list[tuple[str, str, Fraction]]] = {
            x.key: [(mv.source, mv.target, mv.per_unit) for mv in x.moves]
            for x in self.extents().values()
        }
        for fl in self.flows().values():
            moves[fl.key] = [(fl.source, fl.target, Fraction(1))]
        net: dict[str, Fraction] = {}
        for key, legs in moves.items():
            total = Fraction(0)
            for source, target, per_unit in legs:
                if source not in facts or target not in facts:
                    continue
                sides = (facts[source].subject, facts[target].subject)
                if sides == (surface.inside, surface.outside):
                    total += per_unit * facts[source].charge
                elif sides == (surface.outside, surface.inside):
                    total -= per_unit * facts[source].charge
            if total:
                net[key] = total
        return net

    @_once
    def _governed(self) -> dict[str, FlowDecl | ExtentDecl]:
        """Everything with a rate: each flow and each cycle."""
        return {**self.flows(), **self.extents()}

    @_once
    def _drawers(self) -> dict[str, tuple[str, ...]]:
        """For each stock, every flow and extent that draws material from it."""
        found: dict[str, list[str]] = {}
        for f in self.flows().values():
            found.setdefault(f.source, []).append(f.key)
        for x in self.extents().values():
            for stock in {c.fact for c in x.changes if c.per_unit < 0}:
                found.setdefault(stock, []).append(x.key)
        return {stock: tuple(sorted(keys)) for stock, keys in found.items()}

    def claimants(self, stock: str) -> tuple[str, ...]:
        """Every flow and extent that draws material from ``stock``."""
        return self._drawers().get(stock, ())

    def _check_sharing(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        shared = {s.stock for s in self.shares().values()}
        for key, fact in self.facts().items():
            if fact.kind is not FactKind.AMOUNT or key in shared:
                continue
            claimants = self.claimants(key)
            if len({c.split(".")[0] for c in claimants}) > 1:
                found.append(
                    Diagnostic(
                        "unshared-stock",
                        Severity.OPEN,
                        (key, *claimants),
                        f"How is {key} divided when {' and '.join(claimants)} draw on it together?",
                        "Each requests material from it, and no owner publishes a policy. "
                        "That the stock cannot go negative leaves the split open.",
                        "A sharing policy published for the stock.",
                    )
                )
        return found

    def _check_objectives(self) -> list[Diagnostic]:
        """Two objectives need an order. The states that do best by one need not do best by the other."""
        declared = sorted(self.objectives())
        if len(declared) < 2:
            return []
        return [
            Diagnostic(
                "unordered-objectives",
                Severity.OPEN,
                tuple(declared),
                f"Which comes first, {' or '.join(declared)}?",
                "Each says what to make largest or smallest, and nothing orders them. "
                "No unknown is chosen by either until that is stated.",
                "One objective that lists every aim in order.",
            )
        ]

    def _check_coverage(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        for r in self.reads():
            if self.coverage(r.fact) is Coverage.TRAJECTORY:
                continue
            given = [s for s in self.supplies() if s.fact == r.fact]
            times = ", ".join(str(s.at) for s in given)
            who = ", ".join(sorted({s.owner for s in given}))
            asked = (
                f"When does {r.via} act?" if r.use == "condition" else f"What is the rate of {r.via}?"
            )
            found.append(
                Diagnostic(
                    "lost-answer",
                    Severity.UNSUPPORTED,
                    (r.via, r.fact),
                    asked,
                    f"{r.via} reads {r.fact} at every instant. {who} supplies it only at {times}.",
                    f"A trajectory for {r.fact}, or a rule sufficient to locate the change.",
                    tuple(f"{r.fact} at {s.at}" for s in given),
                )
            )
        return found

    def _check_promises(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        for c in self.contributions:
            for promise in c.promises:
                for fact in promise.no_effect_on:
                    breakers = [k for k in self.changed_by(fact) if k.split(".")[0] == c.name]
                    if breakers:
                        found.append(
                            Diagnostic(
                                "broken-promise",
                                Severity.ERROR,
                                (c.name, fact, *breakers),
                                f"Does {c.name} leave {fact} alone?",
                                f"It promises to, and {', '.join(breakers)} can change it.",
                                "Withdraw the promise or the change.",
                            )
                        )
        return found

    def _check_rules(self) -> list[Diagnostic]:
        events = self.events()
        found: list[Diagnostic] = []
        for rule in self.rules:
            named = (rule.first, rule.then) if isinstance(rule, Priority) else (rule.a, rule.b)
            for key in named:
                if key not in events:
                    found.append(
                        Diagnostic(
                            "unknown-event",
                            Severity.ERROR,
                            (key,),
                            f"Which event does the joint rule mean by {key}?",
                            "No contribution declares it.",
                            "The key of a declared event.",
                        )
                    )
        # Two rules for one pair of events contradict each other unless they say the same.
        said: dict[frozenset[str], dict[object, JointRule]] = {}
        for rule in self.rules:
            meaning: object
            if isinstance(rule, Priority):
                pair, meaning = frozenset((rule.first, rule.then)), (rule.first, rule.then)
            else:
                pair = meaning = frozenset((rule.a, rule.b))
            said.setdefault(pair, {})[meaning] = rule
        for pair, rules in said.items():
            if len(rules) > 1:
                names = sorted(pair)
                found.append(
                    Diagnostic(
                        "two-orders",
                        Severity.ERROR,
                        tuple(names),
                        f"In which order do {' and '.join(names)} act when both come due at one instant?",
                        "The joint rules contradict each other: "
                        + "; ".join(sorted(str(rule) for rule in rules.values()))
                        + ".",
                        "One rule for the pair.",
                    )
                )
        return found

    def _check_same_instant(self) -> list[Diagnostic]:
        """One event reads a fact another author's event sets.

        If the write would make the reader's condition true, the default applies:
        commit, then reconsider newly enabled actions at the same instant. If the
        write would make it false, or the effect cannot be inspected, the order
        matters and nothing in the declarations settles it.
        """
        found: list[Diagnostic] = []
        events = self.events().values()
        for reader in events:
            for writer in events:
                if reader.owner == writer.owner:
                    continue
                if any(rule.covers(reader.key, writer.key) for rule in self.rules):
                    continue
                for a in writer.sets:
                    if a.fact not in reader.condition.reads:
                        continue
                    why = _order_matters(reader, writer.key, a.fact, a.value)
                    if why is None:
                        continue
                    found.append(
                        Diagnostic(
                            "unsettled-order",
                            Severity.OPEN,
                            (reader.key, writer.key, a.fact),
                            f"Does {reader.key} act if {writer.key} comes due at the same instant?",
                            why,
                            "A priority between the two events, or a statement that both outcomes are kept.",
                            self.unaffected_by(s.fact for s in reader.sets),
                        )
                    )
        return found

    def downstream_of(self, facts: Iterable[str]) -> frozenset[str]:
        """Facts that could come out differently if any of these facts did."""
        uncertain = set(facts)
        grew = True
        while grew:
            grew = False
            for e in self.events().values():
                if uncertain.intersection(e.condition.reads):
                    extra = {a.fact for a in e.sets} - uncertain
                    grew = grew or bool(extra)
                    uncertain |= extra
            for fl in self.flows().values():
                if uncertain.intersection(fl.rate.reads):
                    extra = {fl.source, fl.target} - uncertain
                    grew = grew or bool(extra)
                    uncertain |= extra
        return frozenset(uncertain)

    def unaffected_by(self, facts: Iterable[str]) -> tuple[str, ...]:
        """Facts that come out the same whatever these facts turn out to be."""
        return tuple(sorted(set(self.facts()) - self.downstream_of(facts)))

    # ----- a description a person can read ------------------------------

    def describe(self) -> str:
        facts = self.facts()
        lines: list[str] = []
        for c in self.contributions:
            lines.append(f"{c.name}")
            if c.source:
                lines.append(f"  source     {c.source}")
            published = [f.key for f in c.facts if f.published] + list(c.records)
            private = [f.key for f in c.facts if not f.published]
            if published:
                lines.append(f"  publishes  {', '.join(sorted(published))}")
            if private:
                lines.append(f"  keeps      {', '.join(sorted(private))}")
            reads = sorted(self.reads_of(c.name) - {f.key for f in c.facts})
            if reads:
                lines.append(f"  reads      {', '.join(reads)}")
            for p in c.parameters:
                valid = f", valid from {p.low} through {p.high}" if p.low is not None else ""
                lines.append(f"  parameter  {p.name} = {p.value}{valid}")
            for e in c.events:
                wait = f" held for {e.wait.duration}" if e.wait else ""
                sets = ", ".join(f"{a.fact} = {_show(a.value)}" for a in e.sets)
                lines.append(f"  event      {e.name}: when {e.condition.text}{wait}, set {sets}")
            for fl in c.flows:
                lines.append(f"  flow       {fl.name}: {fl.source} to {fl.target} at {fl.rate.text}")
            for x in c.extents:
                changes = ", ".join(f"{ch.per_unit:+} {ch.fact}" for ch in x.changes)
                lines.append(f"  cycle      {x.name}: at {x.rate.text}, each unit changes {changes}")
            for sig in c.signals:
                steps = ", ".join(f"{_show(v)} from {at}" for at, v in sig.steps)
                lines.append(f"  signal     {sig.fact}: starts {_show(sig.start)}" + (f", {steps}" if steps else ""))
            for ctl in c.controls:
                lines.append(
                    f"  control    {ctl.name}: replace the rate of {ctl.target} with {ctl.rate.text}"
                )
            for sh in c.shares:
                lines.append(
                    f"  share      {sh.stock}: {sh.policy}, capacity {sh.capacity.text}"
                    + (f", first {', '.join(sh.order)}" if sh.order else "")
                )
            for r in c.relations:
                until = f" until {r.until.text}" if r.until else ""
                during = f" while {r.during.text}" if r.during else ""
                lines.append(f"  {r.kind:<10} {r.name}: {r.text}{until}{during}")
            for aimed in c.objectives:
                lines.append(f"  objective  {aimed.name}: {aimed.text}")
            for dv in c.derives:
                lines.append(f"  derive     {dv.name} = {dv.text}")
            for s in c.supplies:
                lines.append(f"  supplies   {s.fact} = {s.value} at {s.at}, with no path between")
            for k in c.claims:
                lines.append(f"  claim      {k}")
            for o in c.opens:
                lines.append(f"  open       {o.question}")
        unpublished = [k for k, f in facts.items() if not f.published]
        lines.append(f"{len(facts)} facts, {len(unpublished)} kept private")
        return "\n".join(lines)

    def to_plain(self) -> dict[str, object]:
        """The whole description as plain data, for saving or comparing."""
        plain = _plain(self)
        assert isinstance(plain, dict)
        return plain


def compose(*parts: Part, rules: Iterable[JointRule] = ()) -> Model:
    """Put contributions side by side. The order given has no meaning."""
    contributions = [_contribution(p) for p in parts]
    seen: set[str] = set()
    again: set[str] = set()
    for c in contributions:
        (again if c.name in seen else seen).add(c.name)
    repeated = sorted(again)
    if repeated:
        raise CompositionError(f"Two contributions share a name: {', '.join(repeated)}.")
    ordered = tuple(sorted((c.normalized() for c in contributions), key=lambda c: c.name))
    return Model(ordered, tuple(sorted(set(rules), key=repr)))


def first(event: KeyLike, *, then: KeyLike) -> Priority:
    """A joint rule. If both come due together, settle ``event`` and recheck ``then``."""
    return Priority(key_of(event), key_of(then))


def either_order(a: KeyLike, b: KeyLike) -> EitherOrder:
    """A joint rule that keeps both outcomes on purpose."""
    return EitherOrder(*sorted((key_of(a), key_of(b))))


class Checkable(Protocol):
    def check(self) -> tuple[Diagnostic, ...]: ...


def lost_answers(before: Checkable, after: Checkable) -> tuple[Diagnostic, ...]:
    """Which subscriber lost which answer when one model or run replaced another.

    Returns every finding that is new and is more than an open question: a reader
    that can no longer be served, or a requested observation that no longer exists.
    """
    had = set(before.check())
    return tuple(d for d in after.check() if d.severity is not Severity.OPEN and d not in had)


# ----- a run: one cell, one start, one set of questions ----------------------


@dataclass(frozen=True)
class Observation:
    """A question about the history. Reading never gives a chance to act.

    ``side`` is ``"settled"`` for the state after everything due at that
    instant has acted, or ``"before"`` for the earlier side.
    """

    what: tuple[str, ...]
    at: Quantity | None = None
    side: str = "settled"


@dataclass(frozen=True)
class Method:
    """How the engine approximates a continuous law. It is never a biological delay."""

    name: str = "accurate"
    step: Quantity | None = None
    tolerance: Fraction = Fraction(1, 10**9)


def accurate(tolerance: Number = Fraction(1, 10**9)) -> Method:
    """Follow each continuous law to a relative tolerance. The engine chooses its own steps."""
    asked = exact(tolerance)
    if not 0 < asked < 1:
        raise ValueError(f"A relative tolerance lies between zero and one. {tolerance} does not.")
    return Method("accurate", None, asked)


def left_edge(step: Quantity) -> Method:
    """Hold every rate from one numerical boundary to the next, a fixed ``step`` apart.

    This is the first edition's paper method. It approximates a continuous law,
    and the answer changes with the step. A run that senses on a schedule
    keeps that schedule whatever the step.
    """
    return Method("left edge", step)


@dataclass(frozen=True)
class Interpretation:
    """How the run reads time. The defaults are chapter 21's proposal.

    ``response`` is ``"continuous"`` when every rate follows the state at
    every instant, or ``"sampled"`` when rates are sensed every
    ``sense_every`` and held between. A sampled response is physics. ``step``
    and ``tolerance`` belong to the numerical method and change no schedule.
    """

    response: str = "continuous"
    settlement: str = "immediate"
    report: str = "settled state"
    external_claims: bool = False
    sense_every: Quantity | None = None
    method: str = "accurate"
    step: Quantity | None = None
    tolerance: Fraction = Fraction(1, 10**9)
    independent_grants: bool = False


@dataclass(frozen=True)
class Expectation:
    """An answer worked out on paper. It is a test for the engine, never a result."""

    what: str
    value: object
    source: str
    at: Quantity | None = None


@dataclass(frozen=True)
class Run:
    """A model, a starting state and the observations requested."""

    label: str
    model: Model
    until: Quantity | None
    start: Mapping[str, StartValue]
    observations: tuple[Observation, ...] = ()
    parameters: Mapping[str, Quantity] = field(default_factory=dict)
    elapsed: Mapping[str, Quantity] = field(default_factory=dict)
    waits_start_at_zero: bool = False
    interpretation: Interpretation = Interpretation()
    expectations: tuple[Expectation, ...] = ()

    def _copy(self, **changes: object) -> Run:
        values = {f.name: getattr(self, f.name) for f in fields(self)}
        values.update(changes)
        return Run(**values)

    def changing(
        self,
        start: Supplied,
        *,
        label: str,
        expectations: Iterable[Expectation] = (),
    ) -> Run:
        """The same run with some starting facts changed. Everything else is shared."""
        return self._copy(
            label=label,
            start={**self.start, **_start(start)},
            expectations=tuple(expectations),
        )

    def with_parameters(
        self,
        parameters: Settings,
        *,
        label: str,
        expectations: Iterable[Expectation] = (),
    ) -> Run:
        merged = {**self.parameters, **{key_of(k): v for k, v in parameters.items()}}
        return self._copy(label=label, parameters=merged, expectations=tuple(expectations))

    def with_rules(self, *rules: JointRule) -> Run:
        return self._copy(model=self.model.with_rules(*rules))

    def with_independent_grants(self) -> Run:
        """Coordinate simultaneous budgets by reserving each award once.

        Each owner allocates against the original requests. A reaction
        performs the least extent awarded by any owner. Unused reservations
        stay in the stock and cannot be reassigned during this allocation.
        Unspecified, conflicting and incomplete policies remain unresolved.
        """
        return self._copy(interpretation=replace(self.interpretation, independent_grants=True))

    def with_model(self, model: Model, *, label: str) -> Run:
        return self._copy(model=model, label=label, expectations=())

    def sensed(
        self, *, every: Quantity, label: str | None = None, expectations: Iterable[Expectation] = ()
    ) -> Run:
        """The same run with every rate sensed on a schedule and held between.

        The schedule starts at time zero. It is part of the physics: a report
        between two sensing instants does not refresh a rate, and neither does
        a finer numerical step.
        """
        reading = replace(self.interpretation, response="sampled", sense_every=every)
        return self._copy(
            interpretation=reading, label=label or self.label, expectations=tuple(expectations)
        )

    def solved_by(self, method: Method, *, label: str | None = None) -> Run:
        """The same run with another numerical method. The declared laws are unchanged."""
        reading = replace(
            self.interpretation, method=method.name, step=method.step, tolerance=method.tolerance
        )
        return self._copy(interpretation=reading, label=label or self.label)

    def parameter(self, key: KeyLike) -> Quantity:
        """The value this run uses, after overrides."""
        k = key_of(key)
        return self.parameters[k] if k in self.parameters else self.model.parameters()[k].value

    def difference(self, other: Run) -> dict[str, tuple[StartValue | None, StartValue | None]]:
        """Starting facts and parameters that differ between two runs."""
        changed: dict[str, tuple[StartValue | None, StartValue | None]] = {}
        for k in sorted({*self.start, *other.start}):
            mine, theirs = self.start.get(k), other.start.get(k)
            if mine != theirs:
                changed[k] = (mine, theirs)
        for k in sorted(self.model.parameters()):
            if k in other.model.parameters() and self.parameter(k) != other.parameter(k):
                changed[k] = (self.parameter(k), other.parameter(k))
        return changed

    def check(self, relations: bool = True) -> tuple[Diagnostic, ...]:
        """Everything the model check finds, plus what this start and these questions add.

        ``relations=False`` leaves out the check that the starting values satisfy the
        balances. That check solves for each unknown in exact fractions, which a
        network of hundreds of unknowns cannot afford. A caller that leaves it out
        has to find a conflict some other way.
        """
        found = [
            *self.model.check(),
            *self._check_start(),
            *self._check_parameters(),
            *self._check_history(),
            *self._check_observations(),
            *(self._check_relations() if relations else ()),
        ]
        return _sorted(found)

    def _check_start(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        facts = self.model.facts()
        for key, declared in facts.items():
            if key in self.model.signals() or declared.kind is FactKind.UNKNOWN:
                continue
            if key not in self.start:
                found.append(
                    Diagnostic(
                        "missing-start",
                        Severity.ERROR,
                        (key,),
                        f"What is {key} at the start?",
                        "No starting value was supplied. A missing value is neither zero nor absent.",
                        "A value, or unknown(reason).",
                    )
                )
        for key, value in self.start.items():
            fact = facts.get(key)
            if fact is None:
                found.append(_unbound(self.label, key, "start"))
            elif isinstance(value, Unknown):
                readers = sorted({r.via for r in self.model.reads() if r.fact == key})
                found.append(
                    Diagnostic(
                        "depends-on-unknown",
                        Severity.OPEN,
                        (key, *readers),
                        f"What do {', '.join(readers) or 'later readers'} do?",
                        f"{key} is unknown at the start: {value.reason}",
                        "The value, or the set of values to carry forward together.",
                        self.model.unaffected_by([key]),
                    )
                )
            elif not _fits(fact, value):
                found.append(
                    Diagnostic(
                        "wrong-value",
                        Severity.ERROR,
                        (key,),
                        f"Can {key} start as {_show(value)}?",
                        f"It is declared as {fact.kind.value}"
                        + (f" in {fact.unit}." if fact.unit else "."),
                        "A value the fact allows.",
                    )
                )
        return found

    def _check_parameters(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        declared = self.model.parameters()
        for key, value in self.parameters.items():
            p = declared.get(key)
            if p is None:
                found.append(_unbound(self.label, key, "parameter"))
            elif value.unit != p.value.unit or (p.nonnegative and value.value < 0):
                found.append(
                    Diagnostic(
                        "wrong-value",
                        Severity.ERROR,
                        (key,),
                        f"Can {key} be {value}?",
                        f"It is declared in {p.value.unit}"
                        + (" and may not be negative." if p.nonnegative else "."),
                        "A value in the declared unit and domain.",
                    )
                )
            elif (p.low is not None and value < p.low) or (p.high is not None and value > p.high):
                found.append(
                    Diagnostic(
                        "wrong-value",
                        Severity.ERROR,
                        (key,),
                        f"Can {key} be {value}?",
                        f"Its author declared it valid from {p.low} through {p.high}.",
                        "A value in the declared range.",
                    )
                )
        return found

    def _check_history(self) -> list[Diagnostic]:
        """A wait already counting at the start needs to know how long it has counted."""
        found: list[Diagnostic] = []
        snapshot: dict[str, StartValue] = {**self.start}
        for key in self.model.parameters():
            snapshot[key] = self.parameter(key)
        for e in self.model.events().values():
            if e.wait is None or e.condition.holds is None:
                continue
            if self.waits_start_at_zero or e.key in self.elapsed:
                continue
            if e.condition.holds(snapshot) is True:
                found.append(
                    Diagnostic(
                        "missing-history",
                        Severity.OPEN,
                        (e.key,),
                        f"When does {e.key} complete?",
                        f"Its condition ({e.condition.text}) already holds at the start, "
                        f"and no elapsed time was supplied. A missing age is not zero.",
                        f"The time already spent, up to {e.wait.duration}, or a statement that waits start at zero.",
                    )
                )
        for key in self.elapsed:
            event = self.model.events().get(key)
            if event is None or event.wait is None:
                found.append(_unbound(self.label, key, "elapsed wait"))
        return found

    def _check_observations(self) -> list[Diagnostic]:
        found: list[Diagnostic] = []
        facts, records = self.model.facts(), self.model.records()
        for obs in self.observations:
            for what in obs.what:
                if what not in facts and what not in records:
                    found.append(_unbound(self.label, what, "observation"))
                    continue
                if what in records or obs.at is None:
                    continue
                if self.model.coverage(what) is Coverage.ENDPOINT:
                    given = [s for s in self.model.supplies() if s.fact == what]
                    if not any(s.at == obs.at for s in given):
                        found.append(
                            Diagnostic(
                                "lost-answer",
                                Severity.UNSUPPORTED,
                                (self.label, what),
                                f"What is {what} at {obs.at}?",
                                f"It is supplied only at {', '.join(str(s.at) for s in given)}.",
                                f"A trajectory for {what}, or a value at {obs.at}.",
                                tuple(f"{what} at {s.at}" for s in given),
                            )
                        )
        return found

    def opening(self, fact: KeyLike) -> Known[StartValue] | Unknown | Inapplicable:
        """What this run supplies for a fact, just before time starts.

        This is the supplied state. It is not the first settled report, which
        needs execution, because an action may be due at the opening.
        """
        key = key_of(fact)
        if key not in self.model.facts():
            return Inapplicable(f"No contribution declares {key}.")
        value = self.start.get(key)
        if value is None:
            return Unknown("No starting value was supplied.", "A value, or unknown(reason).")
        return value if isinstance(value, Unknown) else Known(value)

    # ----- evaluate declared laws on one supplied state ----------------

    def state(self, given: Supplied | None = None) -> dict[str, StartValue]:
        """The supplied state just before time starts, with any values changed by ``given``.

        ``given`` asks a what-if question of the declarations: what would this
        law request if the cell were in that state? It is not a result.
        """
        snapshot: dict[str, StartValue] = {}
        for key, fact in self.model.facts().items():
            if fact.start is not None:
                snapshot[key] = fact.start
        for key, sig in self.model.signals().items():
            snapshot[key] = sig.start
        for key in self.model.parameters():
            snapshot[key] = self.parameter(key)
        snapshot.update(self.start)
        snapshot.update(_start(given or {}))
        return snapshot

    def _requested(self, key: str, snapshot: dict[str, StartValue]) -> Answer[Quantity]:
        declared = self.model._governed().get(key)
        if declared is None:
            return Inapplicable(f"No contribution declares a flow named {key}.")
        missing = Unknown(
            f"The rate of {key} depends on a value that was not supplied.",
            f"Values for {', '.join(declared.rate.reads) or 'its inputs'}.",
        )
        if declared.rate.value is None:
            return Unresolved(f"The rate of {key} is a Python function the framework cannot call.")
        baseline = declared.rate.value(snapshot)
        if baseline is None:
            return missing
        controls = [k for k in self.model.controls().values() if k.target == key]
        if not controls:
            return Known(baseline)
        if len(controls) > 1:
            return Unresolved(
                f"{' and '.join(k.key for k in controls)} each replace the rate of {key}."
            )
        (only,) = controls
        assert only.rate.value is not None
        replaced = only.rate.value({**snapshot, f"{key}.baseline": baseline})
        return missing if replaced is None else Known(replaced)

    def rate(
        self, of: KeyLike, given: Supplied | None = None
    ) -> Answer[Quantity]:
        """The rate a flow or cycle requests in the supplied state, after any control."""
        snapshot = self._resolved(given)
        if isinstance(snapshot, Inconsistent):
            return snapshot
        return self._requested(key_of(of), snapshot)

    def grants(
        self, stock: KeyLike, given: Supplied | None = None
    ) -> Answer[dict[str, Quantity]]:
        """What each claimant on a stock is granted in the supplied state, under its policy."""
        key, snapshot = key_of(stock), self._resolved(given)
        if isinstance(snapshot, Inconsistent):
            return snapshot
        requests: dict[str, Quantity] = {}
        for claimant in self.model.claimants(key):
            asked = self._requested(claimant, snapshot)
            if not isinstance(asked, Known):
                return asked  # type: ignore[return-value]
            requests[claimant] = asked.value
        policies = [s for s in self.model.shares().values() if s.stock == key]
        if not policies:
            if len({c.split(".")[0] for c in requests}) > 1:
                return Unknown(
                    f"No policy shares {key} between {' and '.join(requests)}.",
                    "A sharing policy published for the stock.",
                )
            return Known(requests)
        if len(policies) > 1:
            return Unresolved(f"{' and '.join(p.key for p in policies)} each share {key}.")
        (policy,) = policies
        capacity = policy.capacity.value(snapshot) if policy.capacity.value else None
        if capacity is None:
            return Unknown(f"The capacity of {key} depends on a value that was not supplied.")
        zero = Quantity(Fraction(0), capacity.unit)
        total = sum(requests.values(), zero)
        if policy.policy == "proportional":
            factor = min(Fraction(1), capacity.value / total.value) if total.value else Fraction(0)
            return Known({k: r * factor for k, r in requests.items()})
        granted: dict[str, Quantity] = {}
        left = capacity
        for claimant in [*policy.order, *sorted(set(requests) - set(policy.order))]:
            granted[claimant] = min(requests[claimant], left)
            left = left - granted[claimant]
        return Known({k: granted[k] for k in requests})

    def value(
        self, derived: KeyLike, given: Supplied | None = None
    ) -> Answer[Quantity]:
        """A derived value in the supplied state."""
        key = key_of(derived)
        declared = self.model.derives().get(key)
        if declared is None or declared.value is None:
            return Inapplicable(f"No contribution derives {key}.")
        snapshot = self._resolved(given)
        if isinstance(snapshot, Inconsistent):
            return snapshot
        found = declared.value(snapshot)
        if found is None:
            return Unknown(
                f"{key} depends on a value that was not supplied.", ", ".join(declared.reads)
            )
        return Known(found)

    def _balances(self, snapshot: dict[str, StartValue]) -> dict[str, RelationDecl]:
        active: dict[str, RelationDecl] = {}
        for key, relation in self.model.relations().items():
            if relation.kind != "balance":
                continue
            if relation.during is not None and relation.during.holds is not None:
                holds = relation.during.holds(snapshot)
                if holds is None:
                    raise BalanceUnavailable(
                        f"Could not decide whether {key} applies.", relation.during.reads, snapshot
                    )
                if not holds:
                    continue
            active[key] = relation
        return active

    def residuals(self, given: Supplied | None = None) -> dict[str, Quantity]:
        """How far each balance is from holding in the supplied state. Zero means it holds.

        Use it to check a reported state against the declared balances.
        An unevaluable condition or balance raises BalanceUnavailable, a
        subclass of ValueError. Its missing field names any absent inputs.
        """
        snapshot = self.state(given)
        out: dict[str, Quantity] = {}
        for key, relation in self._balances(snapshot).items():
            assert relation.value is not None
            found = relation.value(snapshot)
            if found is None:
                raise BalanceUnavailable(f"Could not evaluate {key}.", relation.reads, snapshot)
            out[key] = found
        return out

    def _problem(
        self, given: Supplied | None
    ) -> tuple[dict[str, StartValue], list[linear.Free], dict[str, linear.Probe]] | Unresolved | Inconsistent:
        """The supplied state, the unknowns left for the balances, and the balances in force.

        An unknown with a law is state. Its value is supplied, at the start or
        by the question. Every other unknown is recovered from the balances,
        unless the question supplies it.
        """
        snapshot = self.state(given)
        supplied = set(_start(given or {}))
        with_law = {r.of for r in self.model.relations().values() if r.kind == "law"}
        free: list[linear.Free] = []
        for key, fact in sorted(self.model.facts().items()):
            if fact.kind is not FactKind.UNKNOWN or fact.unit is None:
                continue
            unknown = linear.Free(key, fact.unit, fact.low, fact.high)
            if key in supplied or (key in with_law and key in snapshot):
                fixed = snapshot[key]
                if isinstance(fixed, Quantity) and not unknown.allows(fixed.value):
                    return Inconsistent((key,))
            else:
                free.append(unknown)
                snapshot.pop(key, None)
        try:
            active = self._balances(snapshot)
        except BalanceUnavailable as error:
            return Unresolved(str(error))
        # A relation that reads a value nobody supplied says nothing. It is not one that bends.
        available = {k for k, v in snapshot.items() if not isinstance(v, Unknown)}
        available |= {unknown.key for unknown in free}
        reading = [(key, relation.reads) for key, relation in active.items()]
        reading += [(o.key, o.reads) for o in self.model.objectives().values()]
        for key, reads in reading:
            absent = [read for read in reads if read not in available]
            if absent:
                return Unresolved(f"{key} reads {absent[0]}, which was not supplied.")

        def probing(
            evaluate: Callable[[Mapping[str, StartValue]], Quantity | None],
        ) -> linear.Probe:
            return lambda values: evaluate({**snapshot, **values})

        return (
            snapshot,
            free,
            {k: probing(r.value) for k, r in active.items() if r.value is not None},
        )

    def _aims(self, snapshot: Mapping[str, StartValue]) -> list[linear.Aim] | Unknown:
        """The published aims in order, each read in the supplied state."""
        declared = self.model.objectives()
        if len(declared) > 1:
            return Unknown(
                f"Nothing says which of {' and '.join(sorted(declared))} comes first.",
                "One objective that lists every aim in order.",
            )
        aims: list[linear.Aim] = []
        for found in declared.values():
            for aim in found.aims:
                assert aim.value is not None

                def probe(
                    values: Mapping[str, Quantity], evaluate: Value = aim.value
                ) -> Quantity | None:
                    return evaluate({**snapshot, **values})

                aims.append(linear.Aim(aim, probe))
        return aims

    def _resolved(self, given: Supplied | None) -> dict[str, StartValue] | Inconsistent:
        """The supplied state, with every unknown the balances and the objective determine filled in."""
        problem = self._problem(given)
        if isinstance(problem, Inconsistent):
            return problem
        if isinstance(problem, Unresolved):
            return self.state(given)
        snapshot, free, balances = problem
        opening = self.state(given)
        ordered = self._aims(snapshot)
        aims = ordered if isinstance(ordered, list) else []
        mentioned = {
            read for r in self.model.relations().values() if r.kind == "balance" for read in r.reads
        }
        mentioned.update(read for aim in aims for read in aim.declaration.reads)
        for unknown in free:
            if unknown.key not in mentioned:
                if unknown.key in opening:
                    snapshot[unknown.key] = opening[unknown.key]
                continue

            def asked(values: Mapping[str, Quantity], key: str = unknown.key) -> Quantity | None:
                return values.get(key)

            found = linear.solve(asked, unknown.unit, balances, free, aims)
            if isinstance(found, Inconsistent):
                return found
            if isinstance(found, Known):
                snapshot[unknown.key] = found.value
        return snapshot

    def solve(
        self, what: Amount | KeyLike, given: Supplied | None = None
    ) -> Answer[Quantity]:
        """The value the declared balances give an unknown, or an expression, in the supplied state.

        A linear system is decided exactly: one value, a range, or a proven
        conflict. Anything else is reported as unresolved. Where an objective
        is published, the answer is taken over the states that do best by it.
        """
        problem = self._problem(given)
        if isinstance(problem, (Inconsistent, Unresolved)):
            return problem
        snapshot, free, balances = problem
        aims = self._aims(snapshot)
        if isinstance(aims, Unknown):
            return aims
        if isinstance(what, Amount):
            expression = what

            def asked(values: Mapping[str, Quantity]) -> Quantity | None:
                return expression._value({**snapshot, **values}, Direct())

            unit = what.unit
        else:
            key = key_of(what)
            fact = self.model.facts().get(key)
            if fact is None or fact.unit is None:
                return Inapplicable(f"No contribution declares an amount named {key}.")

            def asked(values: Mapping[str, Quantity]) -> Quantity | None:
                found = {**snapshot, **values}.get(key)
                return found if isinstance(found, Quantity) else None

            unit = fact.unit
        return linear.solve(asked, unit, balances, free, aims)

    def rate_of_change(
        self, of: KeyLike, given: Supplied | None = None
    ) -> Answer[Quantity]:
        """What the declared laws give as the rate of change of one quantity in the supplied state."""
        key = key_of(of)
        laws = [r for r in self.model.relations().values() if r.kind == "law" and r.of == key]
        if not laws:
            return Inapplicable(f"No law gives a rate of change for {key}.")
        snapshot = self._resolved(given)
        if isinstance(snapshot, Inconsistent):
            return snapshot
        total: Quantity | None = None
        for relation in laws:
            found = relation.value(snapshot) if relation.value is not None else None
            if found is None:
                return Unknown(
                    f"{relation.key} reads a value that is neither supplied nor determined.",
                    f"Values for {', '.join(relation.reads)}.",
                )
            total = found if total is None else total + found
        assert total is not None
        return Known(total)

    def _check_relations(self) -> list[Diagnostic]:
        """Do the supplied starting values satisfy the balances?"""
        problem = self._problem(None)
        if isinstance(problem, Inconsistent):
            return [
                Diagnostic(
                    "inconsistent-start", Severity.ERROR, problem.declarations,
                    "Does the starting value respect its declared bounds?",
                    "A fixed value lies outside the allowed range.",
                    "A starting value within the bounds.",
                )
            ]
        if isinstance(problem, Unresolved):
            return []
        _, free, balances = problem
        opening = self.state()
        found: list[Diagnostic] = []
        for unknown in free:

            def asked(values: Mapping[str, Quantity], key: str = unknown.key) -> Quantity | None:
                return values.get(key)

            answer = linear.solve(asked, unknown.unit, balances, free)
            if isinstance(answer, Inconsistent):
                return [
                    Diagnostic(
                        "conflicting-balances",
                        Severity.ERROR,
                        answer.declarations,
                        "Can every balance hold in the supplied starting state?",
                        "No. No values of the unknowns satisfy all of them.",
                        "A corrected starting value or a withdrawn relation.",
                    )
                ]
            start = opening.get(unknown.key)
            if isinstance(answer, Known) and isinstance(start, Quantity) and answer.value != start:
                found.append(
                    Diagnostic(
                        "inconsistent-start",
                        Severity.ERROR,
                        (unknown.key,),
                        f"What is {unknown.key} at the start?",
                        f"It was supplied as {start}. The balances give {answer.value}.",
                        "One definition. Derive the value from the balances or correct the start.",
                    )
                )
        return found

    def execute(self, until: Quantity | None = None) -> Result:
        """Advance this run and return what happened.

        ``until`` overrides the run's own horizon, to stop early and save.
        A description with errors is refused with :class:`ExecutionRefused`.
        A decision nobody supplied is not invented: the result says which
        answers it leaves open, and why.
        """
        from cellmodel.result import execute

        return execute(self, until)

    def resume(self, saved: Saved, until: Quantity | None = None) -> Result:
        """Continue from a saved state. Work already completed is not replayed."""
        from cellmodel.result import execute

        return execute(self, until, saved)


def run(
    model: Model,
    *,
    label: str,
    until: Quantity | None = None,
    start: Supplied | None = None,
    observe: Iterable[Observation] = (),
    parameters: Settings | None = None,
    elapsed: Settings | None = None,
    waits_start_at_zero: bool = False,
    expectations: Iterable[Expectation] = (),
) -> Run:
    """Describe one run. Declared objects and plain keys are both accepted.

    A question about relations alone has no clock. Leave ``until`` out.
    """
    return Run(
        label=label,
        model=model,
        until=until,
        start=_start(start or {}),
        observations=tuple(observe),
        parameters={key_of(k): v for k, v in (parameters or {}).items()},
        elapsed={key_of(k): v for k, v in (elapsed or {}).items()},
        waits_start_at_zero=waits_start_at_zero,
        expectations=tuple(expectations),
    )


def at(time: Quantity, *what: KeyLike) -> Observation:
    """Report these facts at one time, after everything due at that instant has settled."""
    return Observation(tuple(key_of(w) for w in what), time)


def before(time: Quantity, *what: KeyLike) -> Observation:
    """Report these facts on the earlier side of one instant, before anything due there acts."""
    return Observation(tuple(key_of(w) for w in what), time, "before")


def history(*what: KeyLike) -> Observation:
    """Report a published record over the whole run."""
    return Observation(tuple(key_of(w) for w in what))


# ----- helpers ----------------------------------------------------------------


def _start(values: Supplied) -> dict[str, StartValue]:
    out: dict[str, StartValue] = {}
    for k, v in values.items():
        if v is None:
            raise TypeError(
                f"{key_of(k)} was given None. Use nothing for a known absence "
                "or unknown(reason) for a value that was not supplied."
            )
        out[key_of(k)] = v if isinstance(v, (bool, str, Nothing, Quantity, Unknown)) else v.key
    return out


def _fits(fact: FactDecl, value: StartValue | Discrete) -> bool:
    if fact.kind is FactKind.BOOLEAN:
        return isinstance(value, bool)
    if fact.kind is FactKind.CHOICE:
        return not isinstance(value, (bool, Quantity, Unknown)) and value in fact.choices
    if not isinstance(value, Quantity) or value.unit != fact.unit:
        return False
    if fact.kind in (FactKind.QUANTITY, FactKind.UNKNOWN):
        return True
    return value.value >= 0 and (fact.kind is not FactKind.COUNT or value.value.denominator == 1)


def _order_matters(reader: EventDecl, writer: str, fact: str, value: Discrete) -> str | None:
    condition = reader.condition
    if condition.form is Form.OPAQUE or condition.requires is None:
        return (
            f"{reader.key} reads {fact}, and {writer} sets it to {_show(value)}. The condition is "
            "a Python function, so whether the change enables or prevents it cannot be inspected."
        )
    needed = [r.value for r in condition.requires if r.fact == fact]
    if not needed:
        return (
            f"{reader.key} reads {fact}, and {writer} sets it to {_show(value)}. "
            "The condition does not reduce to one required value."
        )
    if all(n == value and type(n) is type(value) for n in needed):
        return None
    return f"{reader.key} needs {fact} to be {_show(needed[0])}. {writer} sets it to {_show(value)}."


def _unbound(where: str, name: str, role: str) -> Diagnostic:
    return Diagnostic(
        "unbound-name",
        Severity.ERROR,
        (where, name),
        f"What does the {role} {name} refer to?",
        "No contribution declares it.",
        "A declared name.",
    )


def _sorted(found: Iterable[Diagnostic]) -> tuple[Diagnostic, ...]:
    unique = dict.fromkeys(found)
    return tuple(sorted(unique, key=lambda d: (_ORDER[d.severity], d.code, d.where)))


def _plain(value: object) -> object:
    if isinstance(value, Enum):
        return value.name
    if isinstance(value, (Quantity, Unit, Fraction, Nothing)):
        return _show(value)
    if is_dataclass(value) and not isinstance(value, type):
        return {
            f.name: _plain(getattr(value, f.name))
            for f in fields(value)
            if f.compare
        }
    if isinstance(value, (tuple, list)):
        return [_plain(v) for v in value]
    if isinstance(value, Mapping):
        return {str(k): _plain(v) for k, v in value.items()}
    return value

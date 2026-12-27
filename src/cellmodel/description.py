"""What evaluating a contribution creates.

A component written in :mod:`cellmodel.components` lowers to the plain records
in this module. They say what a contribution refers to, what it can change, what
governs the change and what it promises to others. They hold no state. The
checks in :mod:`cellmodel.model` and the engine in :mod:`cellmodel.engine` read
these records and nothing else, so another way of writing a contribution needs
only to produce them.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from enum import Enum
from fractions import Fraction
from typing import TYPE_CHECKING, Any, Final, final

from cellmodel.units import Quantity, Unit

if TYPE_CHECKING:
    from cellmodel.evidence import Claim, Product


@final
class Nothing:
    """A known absence, such as *no partner* or *free*.

    Python's ``None`` usually means *not supplied*. The edition keeps a known
    absence apart from a missing value, so the model never uses ``None``.
    """

    _instance: Nothing | None = None

    def __new__(cls) -> Nothing:
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __repr__(self) -> str:
        return "nothing"


nothing: Final = Nothing()
"""The one known absence. Use it as a value of a choice."""


@dataclass(frozen=True)
class Unknown:
    """A value that was not supplied. It is never read as zero or as absent.

    ``needs`` says what would supply it, when the author can tell.
    """

    reason: str
    needs: str = ""

    def __repr__(self) -> str:
        return f"unknown({self.reason!r})"

    def __str__(self) -> str:
        return f"unknown: {self.reason}"


def unknown(reason: str, *, needs: str = "") -> Unknown:
    """Say that a value is not known, why, and what would supply it."""
    return Unknown(reason, needs)


Discrete = bool | str | Nothing
"""A truth value, a named alternative or subject key, or a known absence."""

StartValue = bool | str | Nothing | Quantity | Unknown
Snapshot = Mapping[str, StartValue]
Holds = Callable[[Snapshot], "bool | None"]
Value = Callable[[Snapshot], "Quantity | None"]


class Follows(Enum):
    """What a reference keeps pointing at when the cell changes (chapter 3)."""

    INDIVIDUAL = "this individual, wherever it goes"
    POSITION = "this place on its parent, whoever occupies it"
    OCCUPANT = "whoever occupies a place at the moment of reading"
    OBSERVATION = "what was recorded at an earlier time"


class FactKind(Enum):
    BOOLEAN = "true or false"
    CHOICE = "one of several named alternatives"
    AMOUNT = "a divisible amount changed only by transfers"
    COUNT = "a whole number of things"
    QUANTITY = "a continuous quantity with its own rate of change"
    UNKNOWN = "a value that the declared relations must determine"


class Coverage(Enum):
    """When another contribution may read a fact."""

    TRAJECTORY = "at every instant, including the instant it changes"
    ENDPOINT = "only at stated times"


class Form(Enum):
    """How much of a condition or law the framework can inspect."""

    SYMBOLIC = "structure is declared"
    OPAQUE = "a Python function with declared inputs"
    FUNCTION = "a named pure function applied to declared arguments"


class Interrupt(Enum):
    """What happens to a wait when its condition stops holding."""

    RESET = "progress returns to zero"
    PAUSE = "progress is kept and resumes"
    CANCEL = "the wait ends without acting"


@dataclass(frozen=True)
class SubjectDecl:
    """Something a contribution refers to."""

    key: str
    kind: str
    declared_by: str
    part_of: str | None = None
    follows: Follows = Follows.INDIVIDUAL
    form: Product | None = None
    """The exact molecular form of this copy, when the run binds it to a row of evidence."""


@dataclass(frozen=True)
class FactDecl:
    """A property of a subject that is carried through time."""

    key: str
    subject: str
    name: str
    kind: FactKind
    owner: str
    published: bool
    unit: Unit | None = None
    choices: tuple[Discrete, ...] = ()
    charge: int = 0
    """Elementary charges carried by one particle of this amount."""
    low: Quantity | None = None
    high: Quantity | None = None
    """Bounds an unknown must respect, when its author states them."""
    start: Quantity | None = None
    """The opening value of an unknown, when its author states one."""


@dataclass(frozen=True)
class Requirement:
    """The condition holds only while ``fact`` has ``value``."""

    fact: str
    value: Discrete


@dataclass(frozen=True)
class Threshold:
    """The condition compares an amount with a bound."""

    fact: str
    comparison: str
    bound: str


@dataclass(frozen=True)
class Margin:
    """One comparison inside a condition, as the amount by which its left side exceeds its right.

    The engine follows the margin to find the instant a comparison changes.
    It is zero exactly when the two sides are equal.
    """

    text: str
    comparison: str
    reads: tuple[str, ...]
    value: Value | None = field(default=None, compare=False, repr=False)
    affine: bool = field(default=True, compare=False, repr=False)
    """Whether the margin is a straight line in the amounts it reads.

    A straight line crosses zero at most once on a stretch of constant rates,
    and the crossing can be solved for exactly. A product of two amounts, or
    anything passed through a Python function, has to be searched.
    """


@dataclass(frozen=True)
class ConditionInfo:
    """A statement about the cell that is true or false at an instant.

    ``requires`` is ``None`` when the structure cannot be inspected. ``holds``
    evaluates the condition on a supplied state. ``margins`` lists every
    comparison of amounts inside it, so the instant it changes can be located.
    """

    text: str
    reads: tuple[str, ...]
    form: Form
    requires: tuple[Requirement, ...] | None = None
    thresholds: tuple[Threshold, ...] = ()
    parameters: tuple[str, ...] = ()
    holds: Holds | None = field(default=None, compare=False, repr=False)
    margins: tuple[Margin, ...] = field(default=(), compare=False, repr=False)


@dataclass(frozen=True)
class WaitInfo:
    """An uninterrupted spell the condition must last before the event acts."""

    duration: Quantity
    on_interrupt: Interrupt = Interrupt.RESET
    follows: str | None = None


@dataclass(frozen=True)
class Assignment:
    fact: str
    value: Discrete


@dataclass(frozen=True)
class EventDecl:
    """A change that happens in one occurrence.

    The event acts at the first instant its condition holds. Equality counts,
    and so does the opening of the run. With a wait, the condition must first
    hold for the whole duration.
    """

    owner: str
    name: str
    condition: ConditionInfo
    sets: tuple[Assignment, ...]
    wait: WaitInfo | None = None
    once: bool = True
    records_time: bool = False

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"


@dataclass(frozen=True)
class RateInfo:
    """What governs a flow. ``condition`` is the part that switches it on."""

    text: str
    reads: tuple[str, ...]
    form: Form
    unit: Unit
    condition: ConditionInfo | None = None
    parameters: tuple[str, ...] = ()
    value: Value | None = field(default=None, compare=False, repr=False)
    """Evaluates the law on a supplied state. It is ``None`` where that is unknown."""
    value_reads: tuple[str, ...] = field(default=(), compare=False, repr=False)
    """Facts whose amount enters the rate itself, apart from the condition that switches it."""
    margins: tuple[Margin, ...] = field(default=(), compare=False, repr=False)
    """Every comparison the rate depends on, in its condition or passed to a function."""
    active: Callable[[Mapping[str, Any]], tuple[str, ...]] | None = field(
        default=None, compare=False, repr=False
    )
    """The facts whose amount enters the rate in one state. A rate that is switched off reads none."""
    code: Callable[[Any], str] | None = field(default=None, compare=False, repr=False)
    """Writes the rate as floating-point source, given an emitter. ``None`` if it is switched by a condition."""
    diff: Callable[[Any], tuple[str, dict[str, str]]] | None = field(default=None, compare=False, repr=False)
    """The same, with how the rate changes with each amount it reads."""


EXTERNAL = "external:"
"""Prefix of an endpoint outside the modeled boundary. It is not a fact of the model."""


@dataclass(frozen=True)
class FlowDecl:
    """Work that accrues. Each unit leaves ``source`` and enters ``target`` once."""

    owner: str
    name: str
    source: str
    target: str
    rate: RateInfo

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"


@dataclass(frozen=True)
class SignalDecl:
    """A supplied history. The fact changes only at the stated times."""

    owner: str
    fact: str
    start: bool
    steps: tuple[tuple[Quantity, bool], ...]


@dataclass(frozen=True)
class ControlDecl:
    """A replacement for the effective rate of someone's flow.

    The replacement reads the flow's baseline at each evaluation. It never
    edits the stored parameter.
    """

    owner: str
    name: str
    target: str
    rate: RateInfo

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"


@dataclass(frozen=True)
class ShareDecl:
    """How one stock's owner turns requests into grants (chapter 10)."""

    owner: str
    name: str
    stock: str
    capacity: RateInfo
    policy: str
    order: tuple[str, ...] = ()

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"


@dataclass(frozen=True)
class Change:
    """One unit of extent changes ``fact`` by this signed amount."""

    fact: str
    per_unit: Fraction


@dataclass(frozen=True)
class Move:
    """One unit of extent moves this much from ``source`` to ``target``."""

    source: str
    target: str
    per_unit: Fraction


@dataclass(frozen=True)
class ExtentDecl:
    """Work that accrues along one extent. Each unit applies every listed change once."""

    owner: str
    name: str
    rate: RateInfo
    changes: tuple[Change, ...]
    moves: tuple[Move, ...] = ()
    until: ConditionInfo | None = None

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"


@dataclass(frozen=True)
class RelationDecl:
    """A relation the solution must satisfy. There is no instruction to evaluate it first.

    A ``law`` gives the rate of change of ``of``. A ``balance`` is an expression
    that must equal zero.
    """

    owner: str
    name: str
    kind: str
    text: str
    reads: tuple[str, ...]
    unit: Unit
    of: str | None = None
    parameters: tuple[str, ...] = ()
    during: ConditionInfo | None = None
    until: ConditionInfo | None = None
    value: Value | None = field(default=None, compare=False, repr=False)
    margins: tuple[Margin, ...] = field(default=(), compare=False, repr=False)
    affine: bool = field(default=True, compare=False, repr=False)
    """Whether a balance is a straight line in the amounts and unknowns it reads."""
    linear: Callable[[Any], tuple[str, dict[str, str]]] | None = field(default=None, compare=False, repr=False)
    """Writes a balance as floating-point source: a constant, and a coefficient for each chosen unknown."""

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"


@dataclass(frozen=True)
class AimDecl:
    """One aim of an objective: as much, or as little, of an expression as the feasible set allows."""

    most: bool
    text: str
    reads: tuple[str, ...]
    unit: Unit
    parameters: tuple[str, ...] = ()
    value: Value | None = field(default=None, compare=False, repr=False)
    linear: Callable[[Any], tuple[str, dict[str, str]]] | None = field(default=None, compare=False, repr=False)


@dataclass(frozen=True)
class ObjectiveDecl:
    """What the solution does best by. The balances and the bounds of the unknowns are its feasible set.

    The aims are in order. A later aim is the tie policy for the earlier ones:
    it chooses among the states that already do best. What no aim settles
    stays a range.
    """

    owner: str
    name: str
    aims: tuple[AimDecl, ...]

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"

    @property
    def reads(self) -> tuple[str, ...]:
        return tuple(sorted({read for aim in self.aims for read in aim.reads}))

    @property
    def text(self) -> str:
        return ", then ".join(f"{'most' if aim.most else 'least'} {aim.text}" for aim in self.aims)


@dataclass(frozen=True)
class DeriveDecl:
    """A value computed from other facts. Reading it changes nothing."""

    owner: str
    name: str
    text: str
    reads: tuple[str, ...]
    unit: Unit
    value: Value | None = field(default=None, compare=False, repr=False)

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"


@dataclass(frozen=True)
class BoundaryDecl:
    """A surface with two sides. The positive direction runs from inside to outside."""

    key: str
    inside: str
    outside: str
    declared_by: str


@dataclass(frozen=True)
class ParameterDecl:
    """A setting fixed for a run. The run may override the value."""

    owner: str
    name: str
    value: Quantity
    nonnegative: bool = False
    low: Quantity | None = None
    high: Quantity | None = None
    """The range in which the value is valid, when its author states one."""

    @property
    def key(self) -> str:
        return f"{self.owner}.{self.name}"


@dataclass(frozen=True)
class SupplyDecl:
    """A value supplied for one stated time, with no path between."""

    owner: str
    fact: str
    at: Quantity
    value: Quantity


@dataclass(frozen=True)
class PromiseDecl:
    """Terms another author can rely on."""

    owner: str
    no_effect_on: tuple[str, ...]
    text: str = ""


@dataclass(frozen=True)
class OpenDecl:
    """A question the contribution leaves to someone else."""

    owner: str
    question: str
    about: tuple[str, ...] = ()


@dataclass(frozen=True)
class Contribution:
    """Everything one author declared, in a form independent of how it was written."""

    name: str
    source: str = ""
    subjects: tuple[SubjectDecl, ...] = ()
    facts: tuple[FactDecl, ...] = ()
    parameters: tuple[ParameterDecl, ...] = ()
    events: tuple[EventDecl, ...] = ()
    flows: tuple[FlowDecl, ...] = ()
    supplies: tuple[SupplyDecl, ...] = ()
    records: tuple[str, ...] = ()
    promises: tuple[PromiseDecl, ...] = ()
    opens: tuple[OpenDecl, ...] = ()
    claims: tuple[Claim, ...] = ()
    """Grounds for an author's choices (chapter 2). A claim has no clock."""
    signals: tuple[SignalDecl, ...] = ()
    controls: tuple[ControlDecl, ...] = ()
    shares: tuple[ShareDecl, ...] = ()
    extents: tuple[ExtentDecl, ...] = ()
    relations: tuple[RelationDecl, ...] = ()
    objectives: tuple[ObjectiveDecl, ...] = ()
    derives: tuple[DeriveDecl, ...] = ()
    boundaries: tuple[BoundaryDecl, ...] = ()

    def normalized(self) -> Contribution:
        """Sort every list, so the order of lines in a file carries no meaning."""
        return Contribution(
            name=self.name,
            source=self.source,
            subjects=tuple(sorted(self.subjects, key=lambda s: s.key)),
            facts=tuple(sorted(self.facts, key=lambda f: f.key)),
            parameters=tuple(sorted(self.parameters, key=lambda p: p.key)),
            events=tuple(sorted(self.events, key=lambda e: e.key)),
            flows=tuple(sorted(self.flows, key=lambda f: f.key)),
            supplies=tuple(sorted(self.supplies, key=lambda s: (s.fact, s.at.value))),
            records=tuple(sorted(self.records)),
            promises=tuple(sorted(self.promises, key=lambda p: p.no_effect_on)),
            opens=tuple(sorted(self.opens, key=lambda o: o.question)),
            claims=tuple(sorted(self.claims, key=str)),
            signals=tuple(sorted(self.signals, key=lambda x: x.fact)),
            controls=tuple(sorted(self.controls, key=lambda x: x.key)),
            shares=tuple(sorted(self.shares, key=lambda x: x.key)),
            extents=tuple(sorted(self.extents, key=lambda x: x.key)),
            relations=tuple(sorted(self.relations, key=lambda x: x.key)),
            objectives=tuple(sorted(self.objectives, key=lambda x: x.key)),
            derives=tuple(sorted(self.derives, key=lambda x: x.key)),
            boundaries=tuple(sorted(self.boundaries, key=lambda x: x.key)),
        )


@dataclass(frozen=True)
class Priority:
    """If both events come due at one instant, settle ``first`` and recheck ``then``."""

    first: str
    then: str

    def covers(self, a: str, b: str) -> bool:
        return {self.first, self.then} == {a, b}

    def __str__(self) -> str:
        return f"{self.first} first, then recheck {self.then}"


@dataclass(frozen=True)
class EitherOrder:
    """Leave the order open on purpose. A result may then hold both outcomes."""

    a: str
    b: str

    def covers(self, a: str, b: str) -> bool:
        return {self.a, self.b} == {a, b}

    def __str__(self) -> str:
        return f"{self.a} and {self.b} in either order, keeping both outcomes"


JointRule = Priority | EitherOrder

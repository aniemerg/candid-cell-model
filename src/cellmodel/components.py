"""Components: one author's contribution, written as a typed class.

Annotated attributes are **ports**: local names for the subjects and published
facts the component needs. Everything else in the class body is the
component's own state and behavior. Conditions are symbolic.

The run file creates the cell's subjects and wires every port::

    exchange = Exchange(capped=skeleton.capped, filament=actin_in_F, supply=actin_in_L)

The type checker sees that call. A missing port, a private fact wired into a
port that needs a published one, and an amount wired where a flag is needed are
all reported before anything is imported. A component can be instantiated twice
for two filaments.

Stage 1 compared this shape with two others. Only the chosen shape is kept here.
"""

from __future__ import annotations

import copy
from collections.abc import Sequence
from fractions import Fraction
from typing import ClassVar, Self, dataclass_transform, overload

from cellmodel.description import (
    EXTERNAL,
    BoundaryDecl,
    Change,
    Contribution,
    ControlDecl,
    DeriveDecl,
    EventDecl,
    AimDecl,
    ExtentDecl,
    FactDecl,
    FactKind,
    FlowDecl,
    Follows,
    Move,
    ObjectiveDecl,
    OpenDecl,
    ParameterDecl,
    PromiseDecl,
    RelationDecl,
    ShareDecl,
    SignalDecl,
    SubjectDecl,
    SupplyDecl,
    Value,
)
from cellmodel.evidence import Product
from cellmodel.expr import (
    Amount,
    AmountFact,
    Baseline,
    BoolFact,
    ChoiceFact,
    ChoiceValue,
    Condition,
    Effect,
    FactRef,
    Held,
    Parameter,
    HasKey,
    Rate,
    Subject,
    UnknownAmount,
    _lower_choice,
    as_rate,
    function,
    held,
    total,
    when,
)
from cellmodel.units import Number, Quantity, Unit, UnitError, each, exact, per_time

__all__ = [
    "Balance",
    "balance",
    "Cell",
    "Choice",
    "choice",
    "Component",
    "Control",
    "control",
    "Cycle",
    "cycle",
    "derive",
    "Derived",
    "Event",
    "event",
    "External",
    "external",
    "Flag",
    "flag",
    "Flow",
    "flow",
    "FlowPort",
    "form",
    "function",
    "held",
    "Law",
    "law",
    "move",
    "no_effect_on",
    "open_question",
    "parameter",
    "Policy",
    "priority",
    "proportional",
    "published",
    "PublishedChoice",
    "PublishedFlag",
    "quantity",
    "QuantityFact",
    "reads_amount",
    "reads_flag",
    "reads_flow",
    "reads_variable",
    "Record",
    "role",
    "Share",
    "share",
    "Signal",
    "signal",
    "spend",
    "Stock",
    "Subject",
    "supplies",
    "Tally",
    "Variable",
    "variable",
    "total",
    "when",
    "WiringError",
]


class WiringError(TypeError):
    """A port was left unwired or wired to the wrong kind of thing."""


# ----- the types an author annotates ports with -------------------------------


class Flag(BoolFact):
    """A true-or-false fact a component owns."""

    def __init__(
        self,
        key: str | None = None,
        *,
        on: Subject | None = None,
        published: bool = False,
        port: bool = False,
    ) -> None:
        super().__init__(key, published=published)
        self.on = on
        self.port = port


class PublishedFlag(Flag):
    """A true-or-false fact another component may rely on."""


class Choice(ChoiceFact):
    """A fact holding one of several alternatives, owned by a component."""

    def __init__(
        self,
        key: str | None = None,
        options: tuple[ChoiceValue, ...] = (),
        *,
        on: Subject | None = None,
        published: bool = False,
    ) -> None:
        super().__init__(key, options, published=published)
        self.on = on


class PublishedChoice(Choice):
    """A choice another component may rely on."""


class Stock(AmountFact):
    """A shared amount. Components contribute transfers. The cell owns the total."""

    def __init__(self, key: str | None, unit: Unit, *, port: bool = False, charge: int = 0) -> None:
        super().__init__(key, unit, published=True)
        self.port = port
        self.charge = charge


class Tally(Stock):
    """A whole number of things. No fractional use."""

    def __init__(self, key: str | None, *, port: bool = False) -> None:
        super().__init__(key, each, port=port)


class _Role(Subject):
    def __init__(self, kind: str, of: Subject | None, follows: Follows | None) -> None:
        super().__init__(None, kind, part_of=of, follows=follows or Follows.INDIVIDUAL)
        self.required_follows = follows


# ----- ports: annotated attributes, wired by the run ---------------------------


def role(kind: str, *, of: Subject | None = None, follows: Follows | None = None) -> Subject:
    """A subject the run must supply. ``follows`` states the reference this component needs."""
    return _Role(kind, of, follows)


def reads_flag() -> PublishedFlag:
    """A published true-or-false fact the run must wire."""
    return PublishedFlag(port=True, published=True)


def reads_amount(unit: Unit) -> Stock:
    """A shared amount the run must wire. The component may read it and transfer through it."""
    return Stock(None, unit, port=True)


# ----- the component's own declarations ----------------------------------------


def flag(*, on: Subject) -> Flag:
    """A true-or-false fact on one of this component's subjects."""
    return Flag(on=on)


def choice(*, on: Subject, one_of: Sequence[ChoiceValue]) -> Choice:
    """A fact holding one of several alternatives."""
    return Choice(None, tuple(one_of), on=on)


@overload
def published(fact: Flag) -> PublishedFlag: ...
@overload
def published(fact: Choice) -> PublishedChoice: ...
def published(fact: Flag | Choice) -> PublishedFlag | PublishedChoice:
    """Let other components rely on this fact. Its type changes, so wiring is checked."""
    if isinstance(fact, Flag):
        return PublishedFlag(on=fact.on, published=True)
    return PublishedChoice(None, fact.options, on=fact.on, published=True)


def parameter(
    value: Quantity | Number,
    *,
    nonnegative: bool = False,
    within: tuple[Number, Number] | None = None,
) -> Parameter:
    """A setting fixed for a run. The run may override it.

    A component constructor may supply its own default by this setting's
    name. A bare number is dimensionless. ``within`` applies to every default
    and to explicit run overrides.
    """
    quantity = value if isinstance(value, Quantity) else Quantity(exact(value), Unit())
    made = Parameter(None, quantity, nonnegative=nonnegative)
    if within is not None:
        low, high = (Quantity(exact(b), quantity.unit) for b in within)
        if not low <= quantity <= high:
            raise ValueError(f"{quantity} is outside the valid range {low} through {high}.")
        made.within = (low, high)
    return made


def _instance_default(key: str, declaration: Parameter, given: object) -> Quantity:
    if isinstance(given, Quantity):
        quantity = given
    elif isinstance(given, (int, float, Fraction)) and not isinstance(given, bool):
        quantity = Quantity(exact(given), Unit())
    else:
        raise WiringError(f"{key} needs a quantity or dimensionless number.")
    if quantity.unit != declaration.unit:
        raise UnitError(f"{key} is in {declaration.unit}. The supplied value is in {quantity.unit}.")
    if declaration.within is not None:
        low, high = declaration.within
        if not low <= quantity <= high:
            raise ValueError(f"{key} must be between {low} and {high}. Got {quantity}.")
    return quantity


class Record:
    """A published history: a flow's accepted transfers or an event's occurrences."""

    def __init__(self, key: str) -> None:
        self.key = key

    def __repr__(self) -> str:
        return self.key


class Event:
    """A declared event. On an instance, ``key`` and ``history`` name it in the model."""

    def __init__(
        self,
        condition: Condition,
        wait: Held | None,
        sets: tuple[Effect, ...],
        once: bool,
        record_time: bool,
        publish_history: bool,
    ) -> None:
        self.condition = condition
        self.wait = wait
        self.sets = sets
        self.once = once
        self.record_time = record_time
        self.publish_history = publish_history
        self._key: str | None = None

    @property
    def key(self) -> str:
        if self._key is None:
            raise LookupError("This event has no key until its component is instantiated.")
        return self._key

    @property
    def history(self) -> Record:
        return Record(f"{self.key}.history")


def event(
    *,
    when: Condition | None = None,
    after: Held | None = None,
    sets: Sequence[Effect],
    once: bool = True,
    record_time: bool = False,
    publish_history: bool = False,
) -> Event:
    """A change that happens in one occurrence.

    Give ``when`` to act at the first instant a condition holds, or ``after`` to
    act once a condition has lasted. Equality counts, and so does the opening
    of the run. The event acts once unless ``once=False``.
    """
    if (when is None) == (after is None):
        raise TypeError("Give exactly one of when= and after=.")
    condition = when if when is not None else after.condition if after is not None else None
    assert condition is not None
    return Event(condition, after, tuple(sets), once, record_time, publish_history)


class External:
    """An endpoint outside the modeled boundary, such as precursors the model does not track."""

    def __init__(self, label: str) -> None:
        self.key = f"{EXTERNAL}{label}"


def external(label: str) -> External:
    """Material that crosses the modeled boundary. The model keeps no stock of it."""
    return External(label)


class Flow:
    """A declared flow. On an instance, ``key`` and ``total`` name it in the model."""

    port = False

    def __init__(
        self, source: Stock | External, target: Stock | External, rate: Rate, publish_total: bool
    ) -> None:
        self.source = source
        self.target = target
        self.rate = rate
        self.publish_total = publish_total
        self._key: str | None = None

    @property
    def baseline(self) -> Amount:
        """The rate this flow's own author declared. A control reads it at each evaluation."""
        return Baseline(self, self.rate.value.unit)

    @property
    def key(self) -> str:
        if self._key is None:
            raise LookupError("This flow has no key until its component is instantiated.")
        return self._key

    @property
    def total(self) -> Record:
        return Record(f"{self.key}.total")


def flow(
    *,
    source: Stock | External,
    target: Stock | External,
    rate: Rate | Amount | Quantity,
    publish_total: bool = False,
) -> Flow:
    """Work that accrues. Each unit leaves ``source`` and enters ``target`` once.

    The rate is a request. Where a stock is shared, its owner's policy decides
    what is granted.
    """
    return Flow(source, target, as_rate(rate), publish_total)


class FlowPort(Flow):
    """Someone else's flow, wired by the run. This component may read or control it."""

    port = True

    def __init__(self, unit: Unit) -> None:
        self.unit = unit
        self._key = None

    @property
    def baseline(self) -> Amount:
        return Baseline(self, self.unit)


def reads_flow(unit: Unit) -> Flow:
    """A flow another component declared. The run must wire it."""
    return FlowPort(unit)


class Supply:
    def __init__(self, fact: Stock, at: Quantity, value: Quantity) -> None:
        self.fact, self.at, self.value = fact, at, value


def supplies(fact: Stock, *, at: Quantity, value: Quantity) -> Supply:
    """Supply a value for one stated time, with no path between."""
    return Supply(fact, at, value)


class Terms:
    def __init__(self, facts: tuple[FactRef, ...], text: str) -> None:
        self.facts, self.text = facts, text


def no_effect_on(*facts: FactRef, text: str = "") -> Terms:
    """Terms another author can rely on. Composition checks them."""
    return Terms(facts, text)


class OpenQuestion:
    def __init__(self, question: str, about: tuple[FactRef, ...]) -> None:
        self.question, self.about = question, about


def open_question(question: str, *, about: Sequence[FactRef] = ()) -> OpenQuestion:
    """A question this component leaves to someone else."""
    return OpenQuestion(question, tuple(about))


# ----- laws beyond a transfer: signals, controls, shares, cycles, relations ------


class Signal(Flag):
    """A supplied history of a true-or-false value. Nothing in the model changes it."""

    def __init__(self, key: str | None, start: bool, steps: tuple[tuple[Quantity, bool], ...]) -> None:
        super().__init__(key, published=True)
        self.start, self.steps = start, steps


def signal(start: bool, *, then: Sequence[tuple[Quantity, bool]] = ()) -> Signal:
    """A value supplied for the whole run: its start, and each time it changes."""
    return Signal(None, start, tuple(then))


class _Keyed:
    _key: str | None = None

    @property
    def key(self) -> str:
        if self._key is None:
            raise LookupError("This declaration has no key until its component is instantiated.")
        return self._key


class Control(_Keyed):
    def __init__(self, target: Flow, replace: Rate) -> None:
        self.target, self.replace = target, replace


def control(*, target: Flow, replace: Rate | Amount | Quantity) -> Control:
    """Replace the effective rate of a flow. Read ``target.baseline`` to build on its own law."""
    return Control(target, as_rate(replace))


class Policy:
    """How a stock's owner turns requests into grants."""

    def __init__(self, name: str, order: tuple[Flow, ...] = ()) -> None:
        self.name, self.order = name, order


proportional = Policy("proportional")
"""Scale every request by min(1, capacity / total requested). Grant zero if nothing is requested."""


def priority(*flows: Flow) -> Policy:
    """Serve these flows in order, each up to its request, while capacity remains."""
    return Policy("priority", flows)


class Share(_Keyed):
    def __init__(self, stock: Stock, capacity: Rate, policy: Policy) -> None:
        self.stock, self.capacity, self.policy = stock, capacity, policy


def share(stock: Stock, *, capacity: Rate | Amount | Quantity, grant: Policy) -> Share:
    """Publish how requests on a stock become grants. The sum is debited once."""
    return Share(stock, as_rate(capacity), grant)


class Leg:
    def __init__(self, stock: Stock, per_unit: Fraction, to: Stock | None = None) -> None:
        self.stock, self.per_unit, self.to = stock, per_unit, to


def move(amount: Number, source: Stock, target: Stock) -> Leg:
    """Each unit of extent moves this much from ``source`` to ``target``."""
    return Leg(source, exact(amount), target)


def spend(amount: Number, stock: Stock) -> Leg:
    """Each unit of extent uses up this much of ``stock``."""
    return Leg(stock, -exact(amount))


def form(amount: Number, stock: Stock) -> Leg:
    """Each unit of extent makes this much of ``stock``."""
    return Leg(stock, exact(amount))


class Cycle(_Keyed):
    def __init__(self, rate: Rate, legs: tuple[Leg, ...], publish_extent: bool) -> None:
        self.rate, self.legs, self.publish_extent = rate, legs, publish_extent

    @property
    def extent(self) -> Record:
        return Record(f"{self.key}.extent")


def cycle(
    *, rate: Rate | Amount | Quantity, per_cycle: Sequence[Leg], publish_extent: bool = False
) -> Cycle:
    """Work with one common extent. Every listed change happens once for each unit of it."""
    return Cycle(as_rate(rate), tuple(per_cycle), publish_extent)


class QuantityFact(AmountFact):
    """A continuous quantity of one subject, such as a position. A law gives its rate."""

    def __init__(self, key: str | None, unit: Unit, *, on: Subject, published: bool = False) -> None:
        super().__init__(key, unit, published=published)
        self.on = on


def quantity(*, on: Subject, unit: Unit, published: bool = False) -> QuantityFact:
    return QuantityFact(None, unit, on=on, published=published)


def _in(unit: Unit, value: Quantity | Number | None) -> Quantity | None:
    if value is None or isinstance(value, Quantity):
        return value
    return Quantity(exact(value), unit)


def variable(
    unit: Unit = each,
    *,
    start: Quantity | Number | None = None,
    low: Quantity | Number | None = None,
    high: Quantity | Number | None = None,
) -> UnknownAmount:
    """A value the declared relations must determine. No line says when to compute it."""
    return UnknownAmount(None, unit, start=_in(unit, start), low=_in(unit, low), high=_in(unit, high))


Variable = UnknownAmount
"""The type of a variable, for annotating a port."""


def reads_variable(unit: Unit = each) -> UnknownAmount:
    """A variable declared elsewhere. The run must wire it."""
    return UnknownAmount(None, unit, port=True)


class Law(_Keyed):
    def __init__(
        self, of: AmountFact | UnknownAmount, rate: Amount, until: Condition | None
    ) -> None:
        if not per_time(of.unit, rate.unit):
            raise UnitError(f"A rate of change of an amount in {of.unit} cannot be in {rate.unit}.")
        self.of, self.rate, self.until = of, rate, until


def law(
    *, of: AmountFact | UnknownAmount, rate: Amount | Quantity, until: Condition | None = None
) -> Law:
    """The rate of change of ``of`` equals ``rate``, until a condition first holds."""
    return Law(of, rate if isinstance(rate, Amount) else _constant(rate), until)


class Balance(_Keyed):
    def __init__(self, left: Amount, right: Amount, during: Condition | None) -> None:
        if left.unit != right.unit:
            raise UnitError(f"A balance cannot equate an amount in {left.unit} with one in {right.unit}.")
        self.left, self.right, self.during = left, right, during


def balance(
    left: Amount, right: Amount | Quantity | Number = 0, *, during: Condition | None = None
) -> Balance:
    """A relation that admissible states must satisfy: ``left`` equals ``right``."""
    if isinstance(right, Amount):
        other = right
    elif isinstance(right, Quantity):
        other = _constant(right)
    else:
        if right != 0 and left.unit != each:
            raise UnitError(f"{right} has no unit. The left side is in {left.unit}.")
        other = _constant(Quantity(exact(right), left.unit))
    return Balance(left, other, during)


class Extreme:
    """One aim: as much, or as little, of ``what`` as the feasible set allows."""

    def __init__(self, what: Amount, most: bool) -> None:
        self.what, self.most = what, most


def most(what: Amount) -> Extreme:
    """As much of ``what`` as the balances and bounds allow."""
    return Extreme(what, True)


def least(what: Amount) -> Extreme:
    """As little of ``what`` as the balances and bounds allow."""
    return Extreme(what, False)


class Objective(_Keyed):
    def __init__(self, aims: tuple[Extreme, ...]) -> None:
        self.aims = aims


def objective(first: Extreme, *then: Extreme) -> Objective:
    """What the solution does best by, among the states its balances and bounds allow.

    The balances and the bounds of the variables are the feasible set. Each
    later aim is the tie policy for the ones before it: it chooses among the
    states that already do best. What no aim settles is reported as a range.
    """
    for aim in (first, *then):
        if not isinstance(aim, Extreme):
            raise TypeError("An objective takes most(...) or least(...) of an amount.")
    return Objective((first, *then))


class Derived(_Keyed):
    def __init__(self, expression: Amount) -> None:
        self.expression = expression


def derive(expression: Amount) -> Derived:
    """A value computed from other facts. Reading it changes nothing."""
    return Derived(expression)


def _constant(value: Quantity) -> Amount:
    from cellmodel.expr import Constant

    return Constant(value)


# ----- the component base class --------------------------------------------------


class _Bound:
    """Resolves the placeholders of one class to the keys of one instance."""

    def __init__(self) -> None:
        self.facts: dict[int, str] = {}
        self.subjects: dict[int, str] = {}
        self.parameters: dict[int, Parameter] = {}
        self.names: dict[int, str] = {}

    def name(self, ref: HasKey) -> str:
        return self.names.get(id(ref)) or ref.key

    def fact(self, ref: FactRef) -> str:
        return self.facts.get(id(ref)) or ref.key

    def subject(self, ref: Subject) -> str:
        return self.subjects.get(id(ref)) or ref.key

    def parameter(self, ref: Parameter) -> str:
        return self.parameters.get(id(ref), ref).key

    def parameter_value(self, ref: Parameter) -> Quantity:
        return self.parameters.get(id(ref), ref).value


_DECLARATIONS = (Subject, FactRef, Parameter, Event, Flow, Supply, Terms, OpenQuestion, _Keyed)


@dataclass_transform(
    kw_only_default=True,
    field_specifiers=(role, reads_flag, reads_amount, reads_flow, reads_variable),
)
class Component:
    """Base class for one author's contribution, written as a typed class."""

    source: ClassVar[str] = ""
    __declared__: ClassVar[dict[str, object]] = {}

    def __init_subclass__(cls) -> None:
        super().__init_subclass__()
        declared: dict[str, object] = {}
        for base in reversed(cls.__mro__):
            for name, value in vars(base).items():
                if isinstance(value, _DECLARATIONS) and not name.startswith("_"):
                    declared[name] = value
        cls.__declared__ = declared

    def __init__(self, **wiring: object) -> None:
        declared = type(self).__declared__
        self._name = type(self).__name__.lower()
        self._resolve = _Bound()
        ports = {n for n, v in declared.items() if isinstance(v, _Role) or getattr(v, "port", False)}
        if missing := sorted(ports - wiring.keys()):
            raise WiringError(f"{self._name} was not given {', '.join(missing)}.")
        if extra := sorted(n for n in wiring.keys() - ports if not isinstance(declared.get(n), Parameter)):
            raise WiringError(f"{self._name} has no port or parameter named {', '.join(extra)}.")
        for name in sorted(ports):
            self._wire(name, declared[name], wiring[name])
        for name, value in declared.items():
            if isinstance(value, _Role) and value.part_of is not None:
                given = wiring[name]
                parent = self._resolve.subject(value.part_of)
                if not isinstance(given, Subject) or given.part_of is None or given.part_of.key != parent:
                    raise WiringError(f"{self._name}.{name} must be a part of {parent}.")
        self._bind_own(declared, wiring)

    def named(self, name: str) -> Self:
        """Give this instance its own name, for a model with two of the same class."""
        self._name = name
        self._bind_own(type(self).__declared__)
        return self

    def _wire(self, name: str, port: object, given: object) -> None:
        where = f"{self._name}.{name}"
        if isinstance(port, _Role):
            if not isinstance(given, Subject):
                raise WiringError(f"{where} needs a subject.")
            if port.required_follows is not None and given.follows is not port.required_follows:
                raise WiringError(
                    f"{where} needs a reference that follows {port.required_follows.value}. "
                    f"{given.key} follows {given.follows.value}."
                )
            self._resolve.subjects[id(port)] = given.key
        elif isinstance(port, UnknownAmount):
            if not isinstance(given, AmountFact) and not isinstance(given, UnknownAmount):
                raise WiringError(f"{where} needs a variable or an amount.")
            if given.unit != port.unit:
                raise UnitError(f"{where} is in {port.unit}. {given.key} is in {given.unit}.")
            self._resolve.facts[id(port)] = given.key
        elif isinstance(port, FlowPort):
            if not isinstance(given, Flow) or given._key is None:
                raise WiringError(f"{where} needs a flow of an instantiated component.")
            unit = given.unit if isinstance(given, FlowPort) else given.rate.value.unit
            if unit != port.unit:
                raise UnitError(f"{where} is in {port.unit}. {given.key} is in {unit}.")
            self._resolve.names[id(port)] = given.key
        elif isinstance(port, Stock):
            if not isinstance(given, AmountFact):
                raise WiringError(f"{where} needs a shared amount.")
            if given.unit != port.unit:
                raise UnitError(f"{where} is in {port.unit}. {given.key} is in {given.unit}.")
            self._resolve.facts[id(port)] = given.key
        elif isinstance(port, Flag):
            if not isinstance(given, BoolFact):
                raise WiringError(f"{where} needs a true-or-false fact.")
            if not given.published:
                raise WiringError(f"{where} needs a published fact. {given.key} is private.")
            self._resolve.facts[id(port)] = given.key
        setattr(self, name, given)

    def _bind_own(self, declared: dict[str, object], wiring: dict[str, object] | None = None) -> None:
        for name, value in declared.items():
            key = f"{self._name}.{name}"
            if getattr(value, "port", False) or isinstance(value, _Role):
                continue
            if isinstance(value, Signal):
                self._resolve.facts[id(value)] = key
                setattr(self, name, Signal(key, value.start, value.steps))
            elif isinstance(value, UnknownAmount):
                self._resolve.facts[id(value)] = key
                setattr(
                    self,
                    name,
                    UnknownAmount(key, value.unit, start=value.start, low=value.low, high=value.high),
                )
            elif isinstance(value, QuantityFact):
                fact_key = f"{self._resolve.subject(value.on)}.{name}"
                self._resolve.facts[id(value)] = fact_key
                setattr(
                    self, name, QuantityFact(fact_key, value.unit, on=value.on, published=value.published)
                )
            elif isinstance(value, _Keyed):
                self._resolve.names[id(value)] = key
                keyed = copy.copy(value)
                keyed._key = key
                setattr(self, name, keyed)
            elif isinstance(value, (Flag, Choice)) and not getattr(value, "port", False):
                assert value.on is not None
                fact_key = f"{self._resolve.subject(value.on)}.{name}"
                self._resolve.facts[id(value)] = fact_key
                bound: object
                if isinstance(value, Flag):
                    bound = type(value)(fact_key, on=value.on, published=value.published)
                else:
                    bound = type(value)(
                        fact_key, value.options, on=value.on, published=value.published
                    )
                setattr(self, name, bound)
            elif isinstance(value, Parameter):
                # Renaming changes the key while retaining the instance's default.
                default = self._resolve.parameter_value(value)
                if wiring is not None and name in wiring:
                    default = _instance_default(key, value, wiring[name])
                setting = Parameter(key, default, nonnegative=value.nonnegative)
                setting.within = value.within
                self._resolve.parameters[id(value)] = setting
                setattr(self, name, setting)
            elif isinstance(value, (Event, Flow)):
                self._resolve.names[id(value)] = key
                handle = copy.copy(value)
                handle._key = key
                setattr(self, name, handle)

    # ----- what evaluating it creates ------------------------------------

    def describe(self) -> Contribution:
        declared, resolve, me = type(self).__declared__, self._resolve, self._name
        facts: list[FactDecl] = []
        parameters: list[ParameterDecl] = []
        events: list[EventDecl] = []
        flows: list[FlowDecl] = []
        given: list[SupplyDecl] = []
        records: list[str] = []
        promises: list[PromiseDecl] = []
        opens: list[OpenDecl] = []
        signals: list[SignalDecl] = []
        controls: list[ControlDecl] = []
        shares: list[ShareDecl] = []
        extents: list[ExtentDecl] = []
        relations: list[RelationDecl] = []
        objectives: list[ObjectiveDecl] = []
        derives: list[DeriveDecl] = []

        def end(point: Stock | External) -> str:
            return point.key if isinstance(point, External) else resolve.fact(point)

        def evaluate(expression: Amount) -> Value:
            return lambda snapshot: expression._value(snapshot, resolve)

        for name, value in declared.items():
            if getattr(value, "port", False) or isinstance(value, _Role):
                continue
            if isinstance(value, Signal):
                key = resolve.fact(value)
                facts.append(FactDecl(key, "", name, FactKind.BOOLEAN, me, published=True))
                signals.append(SignalDecl(me, key, value.start, value.steps))
            elif isinstance(value, UnknownAmount):
                facts.append(
                    FactDecl(
                        resolve.fact(value),
                        "",
                        name,
                        FactKind.UNKNOWN,
                        me,
                        published=True,
                        unit=value.unit,
                        low=value.low,
                        high=value.high,
                        start=value.start,
                    )
                )
            elif isinstance(value, QuantityFact):
                facts.append(
                    FactDecl(
                        resolve.fact(value),
                        resolve.subject(value.on),
                        name,
                        FactKind.QUANTITY,
                        me,
                        published=value.published,
                        unit=value.unit,
                    )
                )
            elif isinstance(value, Control):
                controls.append(
                    ControlDecl(me, name, resolve.name(value.target), value.replace.lower(resolve))
                )
            elif isinstance(value, Share):
                shares.append(
                    ShareDecl(
                        me,
                        name,
                        resolve.fact(value.stock),
                        value.capacity.lower(resolve),
                        value.policy.name,
                        tuple(resolve.name(f) for f in value.policy.order),
                    )
                )
            elif isinstance(value, Cycle):
                changes: list[Change] = []
                moves: list[Move] = []
                for leg in value.legs:
                    if leg.to is None:
                        changes.append(Change(resolve.fact(leg.stock), leg.per_unit))
                    else:
                        source, target = resolve.fact(leg.stock), resolve.fact(leg.to)
                        changes += [Change(source, -leg.per_unit), Change(target, leg.per_unit)]
                        moves.append(Move(source, target, leg.per_unit))
                extents.append(
                    ExtentDecl(me, name, value.rate.lower(resolve), tuple(changes), tuple(moves))
                )
                if value.publish_extent:
                    records.append(f"{me}.{name}.extent")
            elif isinstance(value, Law):
                rate = as_rate(value.rate).lower(resolve)
                relations.append(
                    RelationDecl(
                        owner=me,
                        name=name,
                        kind="law",
                        text=f"d({resolve.fact(value.of)})/dt = {rate.text}",
                        reads=rate.reads,
                        unit=rate.unit,
                        of=resolve.fact(value.of),
                        parameters=rate.parameters,
                        until=value.until.lower(resolve) if value.until is not None else None,
                        value=rate.value,
                        margins=rate.margins,
                    )
                )
            elif isinstance(value, Balance):
                residual = value.left - value.right
                relations.append(
                    RelationDecl(
                        owner=me,
                        name=name,
                        kind="balance",
                        text=f"{value.left._text(resolve)} = {value.right._text(resolve)}",
                        reads=tuple(sorted(set(residual._reads(resolve)))),
                        unit=residual.unit,
                        parameters=tuple(sorted(set(residual._parameters(resolve)))),
                        during=value.during.lower(resolve) if value.during is not None else None,
                        value=evaluate(residual),
                        affine=residual._affine(resolve),
                        linear=lambda emit, residual=residual: residual._linear(resolve, emit),  # type: ignore[misc]
                    )
                )
            elif isinstance(value, Objective):
                objectives.append(
                    ObjectiveDecl(
                        me,
                        name,
                        tuple(
                            AimDecl(
                                aim.most,
                                aim.what._text(resolve),
                                tuple(sorted(set(aim.what._reads(resolve)))),
                                aim.what.unit,
                                tuple(sorted(set(aim.what._parameters(resolve)))),
                                evaluate(aim.what),
                                lambda emit, what=aim.what: what._linear(resolve, emit),  # type: ignore[misc]
                            )
                            for aim in value.aims
                        ),
                    )
                )
            elif isinstance(value, Derived):
                expression = value.expression
                derives.append(
                    DeriveDecl(
                        me,
                        name,
                        expression._text(resolve),
                        tuple(sorted(set(expression._reads(resolve)))),
                        expression.unit,
                        evaluate(expression),
                    )
                )
            elif isinstance(value, (Flag, Choice)) and not getattr(value, "port", False):
                assert value.on is not None
                facts.append(
                    FactDecl(
                        key=resolve.fact(value),
                        subject=resolve.subject(value.on),
                        name=name,
                        kind=FactKind.BOOLEAN if isinstance(value, Flag) else FactKind.CHOICE,
                        owner=me,
                        published=value.published,
                        choices=tuple(_lower_choice(o, resolve) for o in value.options)
                        if isinstance(value, Choice)
                        else (),
                    )
                )
            elif isinstance(value, Parameter):
                low, high = value.within or (None, None)
                parameters.append(
                    ParameterDecl(me, name, resolve.parameter_value(value), value.nonnegative, low, high)
                )
            elif isinstance(value, Event):
                events.append(
                    EventDecl(
                        owner=me,
                        name=name,
                        condition=value.condition.lower(resolve),
                        sets=tuple(e.lower(resolve) for e in value.sets),
                        wait=value.wait.lower(resolve) if value.wait is not None else None,
                        once=value.once,
                        records_time=value.record_time,
                    )
                )
                if value.publish_history:
                    records.append(f"{me}.{name}.history")
            elif isinstance(value, Flow):
                flows.append(
                    FlowDecl(
                        me,
                        name,
                        end(value.source),
                        end(value.target),
                        value.rate.lower(resolve),
                    )
                )
                if value.publish_total:
                    records.append(f"{me}.{name}.total")
            elif isinstance(value, Supply):
                given.append(SupplyDecl(me, resolve.fact(value.fact), value.at, value.value))
            elif isinstance(value, Terms):
                keys = tuple(sorted(resolve.fact(f) for f in value.facts))
                promises.append(PromiseDecl(me, keys, value.text))
            elif isinstance(value, OpenQuestion):
                about = tuple(resolve.fact(f) for f in value.about)
                opens.append(OpenDecl(me, value.question, about))
        return Contribution(
            name=me,
            source=type(self).source,
            facts=tuple(facts),
            parameters=tuple(parameters),
            events=tuple(events),
            flows=tuple(flows),
            supplies=tuple(given),
            records=tuple(records),
            promises=tuple(promises),
            opens=tuple(opens),
            signals=tuple(signals),
            controls=tuple(controls),
            shares=tuple(shares),
            extents=tuple(extents),
            relations=tuple(relations),
            objectives=tuple(objectives),
            derives=tuple(derives),
        )


class Cell:
    """The things a run is about: its subjects and its shared amounts."""

    def __init__(self, name: str, source: str = "") -> None:
        self.name = name
        self.source = source
        self._subjects: list[Subject] = []
        self._forms: dict[str, Product] = {}
        self._stocks: list[tuple[Stock, Subject, str]] = []
        self._boundaries: list[BoundaryDecl] = []
        self._variables: list[UnknownAmount] = []
        self._flags: list[tuple[PublishedFlag, Subject, str]] = []

    def subject(
        self,
        key: str,
        kind: str,
        *,
        of: Subject | None = None,
        follows: Follows = Follows.INDIVIDUAL,
        form: Product | None = None,
    ) -> Subject:
        """Name one thing in this run. ``form`` binds a copy to a row of evidence."""
        subject = Subject(key, kind, part_of=of, follows=follows)
        self._subjects.append(subject)
        if form is not None:
            self._forms[key] = form
        return subject

    def stock(self, on: Subject, name: str, unit: Unit, *, charge: int = 0) -> Stock:
        """A shared amount on a subject. ``charge`` is the charge of one particle."""
        stock = Stock(f"{on.key}.{name}", unit, charge=charge)
        self._stocks.append((stock, on, name))
        return stock

    def variable(
        self,
        name: str,
        unit: Unit = each,
        *,
        start: Quantity | Number | None = None,
        low: Quantity | Number | None = None,
        high: Quantity | Number | None = None,
    ) -> UnknownAmount:
        """An unknown that several contributions constrain together. No one of them owns its value."""
        made = UnknownAmount(name, unit, start=_in(unit, start), low=_in(unit, low), high=_in(unit, high))
        self._variables.append(made)
        return made

    def boundary(self, key: str, *, inside: Subject, outside: Subject) -> str:
        """A surface between two places. Its positive direction runs from inside to outside."""
        self._boundaries.append(BoundaryDecl(key, inside.key, outside.key, self.name))
        return key

    def count(self, on: Subject, name: str) -> Tally:
        """A whole number of things on a subject, such as contacts. It includes zero."""
        tally = Tally(f"{on.key}.{name}")
        self._stocks.append((tally, on, name))
        return tally

    def flag(self, on: Subject, name: str) -> PublishedFlag:
        """A supplied true-or-false fact about a subject, such as which form it is in."""
        made = PublishedFlag(f"{on.key}.{name}", published=True)
        self._flags.append((made, on, name))
        return made

    def describe(self) -> Contribution:
        return Contribution(
            name=self.name,
            source=self.source,
            subjects=tuple(
                SubjectDecl(
                    s.key,
                    s.kind,
                    self.name,
                    s.part_of.key if s.part_of else None,
                    s.follows,
                    self._forms.get(s.key),
                )
                for s in self._subjects
            ),
            facts=tuple(
                FactDecl(
                    key=stock.key,
                    subject=on.key,
                    name=name,
                    kind=FactKind.COUNT if isinstance(stock, Tally) else FactKind.AMOUNT,
                    owner=self.name,
                    published=True,
                    unit=stock.unit,
                    charge=stock.charge,
                )
                for stock, on, name in self._stocks
            )
            + tuple(
                FactDecl(flag.key, on.key, name, FactKind.BOOLEAN, self.name, published=True)
                for flag, on, name in self._flags
            )
            + tuple(
                FactDecl(
                    key=v.key,
                    subject="",
                    name=v.key,
                    kind=FactKind.UNKNOWN,
                    owner=self.name,
                    published=True,
                    unit=v.unit,
                    low=v.low,
                    high=v.high,
                    start=v.start,
                )
                for v in self._variables
            ),
            boundaries=tuple(self._boundaries),
        )

"""Symbolic conditions, amounts and facts.

A component builds these objects while it is written.
Building one never evaluates it. The framework can then see which facts a
condition reads, which value it requires of each and which threshold it waits
for.

Python's ``if``, ``and``, ``or`` and ``not`` would evaluate a condition while
the module is imported. That is always a mistake here, so truth-testing raises
:class:`SymbolicConditionError`. The type checker reports the same mistake
earlier, because these classes show it no ``__bool__``. Use ``&``, ``|`` and
``~``, and :func:`when` for a rate that depends on a condition.

``==`` is left alone. It compares declarations, so a fact can be a dictionary
key. Use :meth:`ChoiceFact.is_` to ask which alternative holds.
"""

from __future__ import annotations

import inspect
from collections.abc import Callable, Iterator, Set
from fractions import Fraction
from typing import TYPE_CHECKING, Any, NoReturn, Protocol

from cellmodel.description import (
    AimDecl,
    Assignment,
    ConditionInfo,
    Discrete,
    Follows,
    Form,
    Interrupt,
    Margin,
    Nothing,
    RateInfo,
    Requirement,
    Snapshot,
    Threshold,
    WaitInfo,
)
from cellmodel.units import Quantity, Unit, UnitError, exact


class SymbolicConditionError(TypeError):
    """A condition about the simulated cell was truth-tested while being written."""


def _refuse_truth(what: str) -> NoReturn:
    raise SymbolicConditionError(
        f"{what} describes the simulated cell and has no truth value while the model is "
        "being written. Python's if, and, or and not would decide it now, before any cell "
        "exists. Combine conditions with &, | and ~, and use when(condition, rate) for a "
        "rate that depends on one."
    )


class NotCompiled(TypeError):
    """This formula has no floating-point form yet. The exact engine can still evaluate it."""


class Emitter(Protocol):
    """Writes one formula as floating-point source. :mod:`cellmodel.kinetics` supplies it."""

    def fact(self, key: str) -> str: ...
    def parameter(self, key: str, declared: Quantity) -> str: ...
    def number(self, value: Fraction) -> str: ...
    def call(self, function: Function[..., Any], arguments: list[tuple[str, Unit]]) -> str: ...
    def varies(self, key: str) -> bool: ...
    def let(self, code: str) -> str: ...
    def slope_of(self, function: Function[..., Any], arguments: list[tuple[str, Unit]], which: int) -> str: ...
    def chosen(self, key: str) -> bool: ...


Straight = tuple[str, dict[str, str]]
"""A formula as a constant plus a coefficient for each chosen unknown, all as floating-point source."""


class _AffineInputs:
    """Check the same expression tree as the float core, without evaluating its coefficients.

    Only the keys of the coefficient map matter. The names below stand for
    values fixed during one solve, even if they change as the run advances.
    """

    def __init__(self, free: Set[str]) -> None:
        self.free = free

    def chosen(self, key: str) -> bool:
        return key in self.free

    def fact(self, key: str) -> str:
        return "state"

    def parameter(self, key: str, declared: Quantity) -> str:
        return "parameter"

    def number(self, value: Fraction) -> str:
        return "constant"

    def call(self, function: Function[..., Any], arguments: list[tuple[str, Unit]]) -> str:
        return "fixed_call"


def is_affine_in(aim: AimDecl, free: Set[str]) -> bool:
    """Can the aim be written as a constant plus a linear combination of the free keys?

    Agreement at a finite set of sample points cannot prove this. Lowering
    rejects products of varying terms, varying denominators and opaque calls
    on chosen unknowns, after each port has resolved to its actual key.
    """
    if free.isdisjoint(aim.reads):
        return True
    if aim.linear is None:
        return False
    try:
        aim.linear(_AffineInputs(free))
    except NotCompiled:
        return False
    return True


Partials = dict[str, str]
"""For each amount a formula reads, the name of its rate of change with that amount."""


def _summed(emit: Emitter, terms: list[str]) -> str:
    return emit.let(" + ".join(terms)) if len(terms) > 1 else terms[0]


class Resolver(Protocol):
    """Turns a reference written by an author into its key in the composed model."""

    def fact(self, ref: FactRef) -> str: ...
    def subject(self, ref: Subject) -> str: ...
    def parameter(self, ref: Parameter) -> str: ...
    def parameter_value(self, ref: Parameter) -> Quantity: ...
    def name(self, ref: HasKey) -> str: ...


class Direct:
    """The resolver for references that already carry their key."""

    def fact(self, ref: FactRef) -> str:
        return ref.key

    def subject(self, ref: Subject) -> str:
        return ref.key

    def parameter(self, ref: Parameter) -> str:
        return ref.key

    def parameter_value(self, ref: Parameter) -> Quantity:
        return ref.value

    def name(self, ref: HasKey) -> str:
        return ref.key


class HasKey(Protocol):
    @property
    def key(self) -> str: ...


class Subject:
    """Something a contribution refers to.

    ``follows`` says what the reference keeps pointing at when the cell changes.
    A filament end declared with :attr:`Follows.POSITION` stays the same end as
    its terminal subunit changes.
    """

    def __init__(
        self,
        key: str | None,
        kind: str,
        *,
        part_of: Subject | None = None,
        follows: Follows = Follows.INDIVIDUAL,
    ) -> None:
        self._key = key
        self.kind = kind
        self.part_of = part_of
        self.follows = follows

    @property
    def key(self) -> str:
        if self._key is None:
            raise LookupError(f"The {self.kind} role has no subject until a run binds it.")
        return self._key

    def __repr__(self) -> str:
        return self._key or f"<{self.kind}>"


ChoiceValue = Subject | Nothing | str


def _lower_choice(value: bool | ChoiceValue, resolve: Resolver) -> Discrete:
    return resolve.subject(value) if isinstance(value, Subject) else value


# ----- conditions -------------------------------------------------------------


class Condition:
    """A statement about the cell that is true or false at an instant."""

    def __and__(self, other: Condition) -> Condition:
        return All(_parts(self, All) + _parts(other, All))

    def __or__(self, other: Condition) -> Condition:
        return AnyOf(_parts(self, AnyOf) + _parts(other, AnyOf))

    def __invert__(self) -> Condition:
        return Not(self)

    if not TYPE_CHECKING:

        def __bool__(self) -> NoReturn:
            _refuse_truth("A condition")

    def lower(self, resolve: Resolver) -> ConditionInfo:
        """The inspectable record of this condition."""

        def holds(snapshot: Snapshot) -> bool | None:
            return self._holds(snapshot, resolve)

        return ConditionInfo(
            text=self._text(resolve),
            reads=tuple(sorted(set(self._reads(resolve)))),
            form=Form.SYMBOLIC,
            requires=tuple(self._requires(resolve)),
            thresholds=tuple(self._thresholds(resolve)),
            parameters=tuple(sorted(set(self._parameters(resolve)))),
            holds=holds,
            margins=tuple(self._margins(resolve)),
        )

    def _text(self, resolve: Resolver) -> str:
        raise NotImplementedError

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        raise NotImplementedError

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        return iter(())

    def _margins(self, resolve: Resolver) -> Iterator[Margin]:
        """Every comparison of amounts inside this condition."""
        return iter(())

    def _requires(self, resolve: Resolver) -> list[Requirement]:
        return []

    def _thresholds(self, resolve: Resolver) -> list[Threshold]:
        return []

    def _holds(self, snapshot: Snapshot, resolve: Resolver) -> bool | None:
        raise NotImplementedError


def _parts(condition: Condition, kind: type[All] | type[AnyOf]) -> tuple[Condition, ...]:
    return condition.parts if isinstance(condition, kind) else (condition,)


class All(Condition):
    def __init__(self, parts: tuple[Condition, ...]) -> None:
        self.parts = parts

    def _text(self, resolve: Resolver) -> str:
        return " and ".join(p._text(resolve) for p in self.parts)

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        for p in self.parts:
            yield from p._reads(resolve)

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        for p in self.parts:
            yield from p._parameters(resolve)

    def _margins(self, resolve: Resolver) -> Iterator[Margin]:
        for p in self.parts:
            yield from p._margins(resolve)

    def _requires(self, resolve: Resolver) -> list[Requirement]:
        return [r for p in self.parts for r in p._requires(resolve)]

    def _thresholds(self, resolve: Resolver) -> list[Threshold]:
        return [t for p in self.parts for t in p._thresholds(resolve)]

    def _holds(self, snapshot: Snapshot, resolve: Resolver) -> bool | None:
        results = [p._holds(snapshot, resolve) for p in self.parts]
        if any(r is False for r in results):
            return False
        return None if any(r is None for r in results) else True


class AnyOf(Condition):
    def __init__(self, parts: tuple[Condition, ...]) -> None:
        self.parts = parts

    def _text(self, resolve: Resolver) -> str:
        return "(" + " or ".join(p._text(resolve) for p in self.parts) + ")"

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        for p in self.parts:
            yield from p._reads(resolve)

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        for p in self.parts:
            yield from p._parameters(resolve)

    def _margins(self, resolve: Resolver) -> Iterator[Margin]:
        for p in self.parts:
            yield from p._margins(resolve)

    def _holds(self, snapshot: Snapshot, resolve: Resolver) -> bool | None:
        results = [p._holds(snapshot, resolve) for p in self.parts]
        if any(r is True for r in results):
            return True
        return None if any(r is None for r in results) else False


class Not(Condition):
    def __init__(self, inner: Condition) -> None:
        self.inner = inner

    def _text(self, resolve: Resolver) -> str:
        inner = self.inner._text(resolve)
        return f"not {inner}" if isinstance(self.inner, BoolFact) else f"not ({inner})"

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        return self.inner._reads(resolve)

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        return self.inner._parameters(resolve)

    def _margins(self, resolve: Resolver) -> Iterator[Margin]:
        return self.inner._margins(resolve)

    def _requires(self, resolve: Resolver) -> list[Requirement]:
        if isinstance(self.inner, BoolFact):
            return [Requirement(resolve.fact(self.inner), False)]
        return []

    def _holds(self, snapshot: Snapshot, resolve: Resolver) -> bool | None:
        inner = self.inner._holds(snapshot, resolve)
        return None if inner is None else not inner


# ----- facts ------------------------------------------------------------------


class FactRef:
    """A property of a subject, addressed by an author."""

    def __init__(self, key: str | None, *, published: bool = False) -> None:
        self._key = key
        self.published = published

    @property
    def key(self) -> str:
        if self._key is None:
            raise LookupError("This fact has no place in a cell until a component is instantiated.")
        return self._key

    def __repr__(self) -> str:
        return self._key or f"<unbound {type(self).__name__}>"


class Effect:
    """One fact takes one value when an event acts."""

    def __init__(self, fact: FactRef, value: bool | ChoiceValue) -> None:
        self.fact = fact
        self.value = value

    def lower(self, resolve: Resolver) -> Assignment:
        return Assignment(resolve.fact(self.fact), _lower_choice(self.value, resolve))


class BoolFact(FactRef, Condition):
    """A fact that is true or false. It can be used directly as a condition."""

    def to(self, value: bool) -> Effect:
        return Effect(self, value)

    def _text(self, resolve: Resolver) -> str:
        return resolve.fact(self)

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        yield resolve.fact(self)

    def _requires(self, resolve: Resolver) -> list[Requirement]:
        return [Requirement(resolve.fact(self), True)]

    def _holds(self, snapshot: Snapshot, resolve: Resolver) -> bool | None:
        value = snapshot.get(resolve.fact(self))
        return value if isinstance(value, bool) else None


class ChoiceFact(FactRef):
    """A fact that holds one of several named alternatives."""

    def __init__(
        self, key: str | None, options: tuple[ChoiceValue, ...], *, published: bool = False
    ) -> None:
        super().__init__(key, published=published)
        self.options = options

    def is_(self, value: ChoiceValue) -> Condition:
        return Is(self, value)

    def to(self, value: ChoiceValue) -> Effect:
        return Effect(self, value)

    if not TYPE_CHECKING:

        def __bool__(self) -> NoReturn:
            _refuse_truth("A fact")


class Is(Condition):
    def __init__(self, fact: ChoiceFact, value: ChoiceValue) -> None:
        self.fact = fact
        self.value = value

    def _text(self, resolve: Resolver) -> str:
        return f"{resolve.fact(self.fact)} is {_lower_choice(self.value, resolve)}"

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        yield resolve.fact(self.fact)

    def _requires(self, resolve: Resolver) -> list[Requirement]:
        return [Requirement(resolve.fact(self.fact), _lower_choice(self.value, resolve))]

    def _holds(self, snapshot: Snapshot, resolve: Resolver) -> bool | None:
        value = snapshot.get(resolve.fact(self.fact))
        if isinstance(value, (str, Nothing)):
            return value == _lower_choice(self.value, resolve)
        return None


# ----- amounts ----------------------------------------------------------------


class Amount:
    """A quantity that can be compared. Comparing builds a condition."""

    unit: Unit

    def __gt__(self, other: Amount | Quantity | int) -> Condition:
        return Compare(self, ">", _amount(other, self.unit))

    def __ge__(self, other: Amount | Quantity | int) -> Condition:
        return Compare(self, ">=", _amount(other, self.unit))

    def __lt__(self, other: Amount | Quantity | int) -> Condition:
        return Compare(self, "<", _amount(other, self.unit))

    def __le__(self, other: Amount | Quantity | int) -> Condition:
        return Compare(self, "<=", _amount(other, self.unit))

    def __add__(self, other: Operand) -> Amount:
        return Arithmetic("+", self, _operand(other, self.unit))

    def __radd__(self, other: Operand) -> Amount:
        return Arithmetic("+", _operand(other, self.unit), self)

    def __sub__(self, other: Operand) -> Amount:
        return Arithmetic("-", self, _operand(other, self.unit))

    def __rsub__(self, other: Operand) -> Amount:
        return Arithmetic("-", _operand(other, self.unit), self)

    def __mul__(self, other: Operand) -> Amount:
        return Arithmetic("*", self, _operand(other, None))

    def __rmul__(self, other: Operand) -> Amount:
        return Arithmetic("*", _operand(other, None), self)

    def __truediv__(self, other: Operand) -> Amount:
        return Arithmetic("/", self, _operand(other, None))

    def __rtruediv__(self, other: Operand) -> Amount:
        return Arithmetic("/", _operand(other, None), self)

    def __neg__(self) -> Amount:
        return Arithmetic("*", Constant(Quantity(Fraction(-1), Unit())), self)

    if not TYPE_CHECKING:

        def __bool__(self) -> NoReturn:
            _refuse_truth("An amount")

    def _text(self, resolve: Resolver) -> str:
        raise NotImplementedError

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        return iter(())

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        return iter(())

    def _value(self, snapshot: Snapshot, resolve: Resolver) -> Quantity | None:
        raise NotImplementedError

    def _functions(self) -> Iterator[str]:
        return iter(())

    def _margins(self, resolve: Resolver) -> Iterator[Margin]:
        """Comparisons this amount depends on, through a condition passed to a function."""
        return iter(())

    def _affine(self, resolve: Resolver) -> bool:
        """Whether this amount is a straight line in the facts it reads."""
        return True

    def _code(self, resolve: Resolver, emit: Emitter) -> str:
        """This amount as floating-point source, in the unit it was declared in."""
        raise NotCompiled(f"{type(self).__name__} has no floating-point form.")

    def _diff(self, resolve: Resolver, emit: Emitter) -> tuple[str, Partials]:
        """This amount and how it changes with each amount it reads, as named floating-point values."""
        raise NotCompiled(f"{type(self).__name__} has no floating-point form.")

    def _linear(self, resolve: Resolver, emit: Emitter) -> Straight:
        """This amount as a straight line in the unknowns an objective or the balances choose."""
        raise NotCompiled(f"{type(self).__name__} has no floating-point form.")


Operand = Amount | Quantity | int | float | Fraction


def _operand(value: Operand, unit: Unit | None) -> Amount:
    """An operand of arithmetic. A bare number is dimensionless, except zero in a sum."""
    if isinstance(value, Amount):
        return value
    if isinstance(value, Quantity):
        return Constant(value)
    if isinstance(value, bool):
        raise TypeError("A truth value is not an amount.")
    if unit is not None and value == 0:
        return Constant(Quantity(Fraction(0), unit))
    return Constant(Quantity(exact(value), Unit()))


class Arithmetic(Amount):
    """A sum, difference, product or quotient of amounts. Units are checked when it is built."""

    def __init__(self, op: str, left: Amount, right: Amount) -> None:
        self.op, self.left, self.right = op, left, right
        if op in "+-":
            if left.unit != right.unit:
                verb = "add" if op == "+" else "subtract"
                raise UnitError(f"Cannot {verb} an amount in {left.unit} and one in {right.unit}.")
            self.unit = left.unit
        else:
            self.unit = left.unit * right.unit if op == "*" else left.unit / right.unit

    def _text(self, resolve: Resolver) -> str:
        left, right = self.left._text(resolve), self.right._text(resolve)
        if self.op in "*/":
            if isinstance(self.left, Arithmetic) and self.left.op in "+-":
                left = f"({left})"
            if isinstance(self.right, Arithmetic):
                right = f"({right})"
            return f"{left} {'×' if self.op == '*' else '/'} {right}"
        if self.op == "-" and isinstance(self.right, Arithmetic) and self.right.op in "+-":
            right = f"({right})"
        return f"{left} {self.op} {right}"

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        yield from self.left._reads(resolve)
        yield from self.right._reads(resolve)

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        yield from self.left._parameters(resolve)
        yield from self.right._parameters(resolve)

    def _functions(self) -> Iterator[str]:
        yield from self.left._functions()
        yield from self.right._functions()

    def _margins(self, resolve: Resolver) -> Iterator[Margin]:
        yield from self.left._margins(resolve)
        yield from self.right._margins(resolve)

    def _affine(self, resolve: Resolver) -> bool:
        if not (self.left._affine(resolve) and self.right._affine(resolve)):
            return False
        if self.op in "+-":
            return True
        fixed_left = not any(self.left._reads(resolve))
        fixed_right = not any(self.right._reads(resolve))
        return fixed_right if self.op == "/" else (fixed_left or fixed_right)

    def _value(self, snapshot: Snapshot, resolve: Resolver) -> Quantity | None:
        left, right = self.left._value(snapshot, resolve), self.right._value(snapshot, resolve)
        if left is None or right is None:
            return None
        if self.op == "+":
            return left + right
        if self.op == "-":
            return left - right
        if self.op == "*":
            return left * right
        return None if right.value == 0 else left / right

    def _code(self, resolve: Resolver, emit: Emitter) -> str:
        return f"({self.left._code(resolve, emit)} {self.op} {self.right._code(resolve, emit)})"

    def _linear(self, resolve: Resolver, emit: Emitter) -> Straight:
        left, in_left = self.left._linear(resolve, emit)
        right, in_right = self.right._linear(resolve, emit)
        constant = f"({left} {self.op} {right})"
        if self.op in "+-":
            terms = dict(in_left)
            for key, c in in_right.items():
                terms[key] = f"({terms[key]} {self.op} {c})" if key in terms else (c if self.op == "+" else f"(-{c})")
            return constant, terms
        if self.op == "*":
            if in_left and in_right:
                raise NotCompiled("A product of two chosen unknowns is not a straight line in them.")
            if in_left:
                return constant, {key: f"({c} * {right})" for key, c in in_left.items()}
            return constant, {key: f"({left} * {c})" for key, c in in_right.items()}
        if in_right:
            raise NotCompiled("A division by a chosen unknown is not a straight line in it.")
        return constant, {key: f"({c} / {right})" for key, c in in_left.items()}

    def _diff(self, resolve: Resolver, emit: Emitter) -> tuple[str, Partials]:
        left, d_left = self.left._diff(resolve, emit)
        right, d_right = self.right._diff(resolve, emit)
        value = emit.let(f"{left} {self.op} {right}")
        partials: Partials = {}
        for read in sorted(set(d_left) | set(d_right)):
            a, b = d_left.get(read), d_right.get(read)
            terms: list[str] = []
            if self.op in "+-":
                if a is not None:
                    terms.append(a)
                if b is not None:
                    terms.append(b if self.op == "+" else emit.let(f"-{b}"))
            elif self.op == "*":
                if a is not None:
                    terms.append(emit.let(f"{a} * {right}"))
                if b is not None:
                    terms.append(emit.let(f"{left} * {b}"))
            else:  # d(l / r) = dl / r - (l / r) dr / r
                if a is not None:
                    terms.append(emit.let(f"{a} / {right}"))
                if b is not None:
                    terms.append(emit.let(f"-{value} * {b} / {right}"))
            partials[read] = _summed(emit, terms)
        return value, partials


class Constant(Amount):
    def __init__(self, quantity: Quantity) -> None:
        self.quantity = quantity
        self.unit = quantity.unit

    def _text(self, resolve: Resolver) -> str:
        return "0" if self.quantity.value == 0 else str(self.quantity)

    def _value(self, snapshot: Snapshot, resolve: Resolver) -> Quantity | None:
        return self.quantity

    def _code(self, resolve: Resolver, emit: Emitter) -> str:
        return emit.number(self.quantity.value)

    def _diff(self, resolve: Resolver, emit: Emitter) -> tuple[str, Partials]:
        return emit.number(self.quantity.value), {}

    def _linear(self, resolve: Resolver, emit: Emitter) -> Straight:
        return emit.number(self.quantity.value), {}


class AmountFact(FactRef, Amount):
    """A divisible amount. Only transfers change it."""

    def __init__(self, key: str | None, unit: Unit, *, published: bool = True) -> None:
        super().__init__(key, published=published)
        self.unit = unit

    def _text(self, resolve: Resolver) -> str:
        return resolve.fact(self)

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        yield resolve.fact(self)

    def _value(self, snapshot: Snapshot, resolve: Resolver) -> Quantity | None:
        value = snapshot.get(resolve.fact(self))
        return value if isinstance(value, Quantity) else None

    def _code(self, resolve: Resolver, emit: Emitter) -> str:
        return emit.fact(resolve.fact(self))

    def _diff(self, resolve: Resolver, emit: Emitter) -> tuple[str, Partials]:
        key = resolve.fact(self)
        name = emit.fact(key)
        return name, ({name: "1.0"} if emit.varies(key) else {})

    def _linear(self, resolve: Resolver, emit: Emitter) -> Straight:
        return emit.fact(resolve.fact(self)), {}


class Parameter(Amount):
    """A setting fixed for a run. A run may override the declared value."""

    def __init__(self, key: str | None, value: Quantity, *, nonnegative: bool = False) -> None:
        if nonnegative and value.value < 0:
            raise ValueError(f"A nonnegative parameter was given {value}.")
        self._key = key
        self.value = value
        self.unit = value.unit
        self.nonnegative = nonnegative
        self.within: tuple[Quantity, Quantity] | None = None

    @property
    def key(self) -> str:
        if self._key is None:
            raise LookupError("This parameter has no owner until a component is instantiated.")
        return self._key

    def _text(self, resolve: Resolver) -> str:
        return resolve.parameter(self)

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        yield resolve.parameter(self)

    def _value(self, snapshot: Snapshot, resolve: Resolver) -> Quantity | None:
        value = snapshot.get(resolve.parameter(self))
        return value if isinstance(value, Quantity) else resolve.parameter_value(self)

    def _code(self, resolve: Resolver, emit: Emitter) -> str:
        return emit.parameter(resolve.parameter(self), resolve.parameter_value(self))

    def _diff(self, resolve: Resolver, emit: Emitter) -> tuple[str, Partials]:
        return self._code(resolve, emit), {}

    def _linear(self, resolve: Resolver, emit: Emitter) -> Straight:
        return self._code(resolve, emit), {}


def _amount(value: Amount | Quantity | int, unit: Unit) -> Amount:
    if isinstance(value, Amount):
        found = value
    elif isinstance(value, Quantity):
        found = Constant(value)
    elif value == 0:
        found = Constant(0 * unit)
    else:
        raise UnitError(f"{value} has no unit. Write it as {value} * {unit}.")
    if found.unit != unit:
        raise UnitError(f"Cannot compare an amount in {unit} with one in {found.unit}.")
    return found


_COMPARE = {
    ">": lambda a, b: a > b,
    ">=": lambda a, b: a >= b,
    "<": lambda a, b: a < b,
    "<=": lambda a, b: a <= b,
}
_FLIP = {">": "<", ">=": "<=", "<": ">", "<=": ">="}


class Compare(Condition):
    def __init__(self, left: Amount, comparison: str, right: Amount) -> None:
        self.left, self.comparison, self.right = left, comparison, right

    def _text(self, resolve: Resolver) -> str:
        return f"{self.left._text(resolve)} {self.comparison} {self.right._text(resolve)}"

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        yield from self.left._reads(resolve)
        yield from self.right._reads(resolve)

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        yield from self.left._parameters(resolve)
        yield from self.right._parameters(resolve)

    def _thresholds(self, resolve: Resolver) -> list[Threshold]:
        if isinstance(self.left, AmountFact):
            return [Threshold(resolve.fact(self.left), self.comparison, self.right._text(resolve))]
        if isinstance(self.right, AmountFact):
            flipped = _FLIP[self.comparison]
            return [Threshold(resolve.fact(self.right), flipped, self.left._text(resolve))]
        return []

    def _margins(self, resolve: Resolver) -> Iterator[Margin]:
        yield from self.left._margins(resolve)
        yield from self.right._margins(resolve)
        difference = Arithmetic("-", self.left, self.right)

        def value(snapshot: Snapshot) -> Quantity | None:
            return difference._value(snapshot, resolve)

        yield Margin(
            text=self._text(resolve),
            comparison=self.comparison,
            reads=tuple(sorted(set(self._reads(resolve)))),
            value=value,
            affine=difference._affine(resolve),
        )

    def _holds(self, snapshot: Snapshot, resolve: Resolver) -> bool | None:
        left, right = self.left._value(snapshot, resolve), self.right._value(snapshot, resolve)
        if left is None or right is None:
            return None
        return bool(_COMPARE[self.comparison](left, right))


# ----- laws -------------------------------------------------------------------


class Rate:
    """A requested rate, and the condition under which it is requested."""

    def __init__(self, value: Amount, condition: Condition | None = None) -> None:
        self.value = value
        self.condition = condition

    def lower(self, resolve: Resolver) -> RateInfo:
        condition = self.condition.lower(resolve) if self.condition is not None else None
        text = self.value._text(resolve)
        reads = set(self.value._reads(resolve))
        parameters = set(self.value._parameters(resolve))
        if condition is not None:
            text = f"{text} while {condition.text}, otherwise zero"
            reads.update(condition.reads)
            parameters.update(condition.parameters)

        def value(snapshot: Snapshot) -> Quantity | None:
            if self.condition is not None:
                holds = self.condition._holds(snapshot, resolve)
                if holds is None:
                    return None
                if holds is False:
                    return Quantity(Fraction(0), self.value.unit)
            return self.value._value(snapshot, resolve)

        margins = list(self.value._margins(resolve))
        if condition is not None:
            margins += condition.margins
        value_reads = tuple(sorted(set(self.value._reads(resolve))))

        def active(snapshot: Snapshot) -> tuple[str, ...]:
            if self.condition is not None and self.condition._holds(snapshot, resolve) is False:
                return ()
            return value_reads

        return RateInfo(
            text=text,
            reads=tuple(sorted(reads)),
            form=Form.FUNCTION if any(self.value._functions()) else Form.SYMBOLIC,
            unit=self.value.unit,
            condition=condition,
            parameters=tuple(sorted(parameters)),
            value=value,
            value_reads=value_reads,
            margins=tuple(margins),
            active=active,
            code=None if self.condition is not None else (lambda emit: self.value._code(resolve, emit)),
            diff=None if self.condition is not None else (lambda emit: self.value._diff(resolve, emit)),
        )


def total(first: Amount, *more: Amount) -> Amount:
    """The sum of many terms, written as a balanced tree.

    A sum built one term at a time is a chain as deep as it is long, and Python will not follow a
    chain of several thousand. One metabolite of a published network can take part in that many reactions.
    """
    parts: tuple[Amount, ...] = (first, *more)
    while len(parts) > 1:
        parts = tuple(
            parts[i] + parts[i + 1] if i + 1 < len(parts) else parts[i] for i in range(0, len(parts), 2)
        )
    return parts[0]


def when(condition: Condition, rate: Amount | Quantity) -> Rate:
    """Request ``rate`` while ``condition`` holds, and zero otherwise."""
    return Rate(_rate_value(rate), condition)


def _rate_value(rate: Amount | Quantity) -> Amount:
    return rate if isinstance(rate, Amount) else Constant(rate)


def as_rate(rate: Rate | Amount | Quantity) -> Rate:
    return rate if isinstance(rate, Rate) else Rate(_rate_value(rate))


class Held:
    """A condition that must last for a whole duration without a break."""

    def __init__(
        self,
        condition: Condition,
        duration: Quantity,
        on_interrupt: Interrupt,
        follows: FactRef | None,
    ) -> None:
        self.condition = condition
        self.duration = duration
        self.on_interrupt = on_interrupt
        self.follows = follows

    def lower(self, resolve: Resolver) -> WaitInfo:
        follows = resolve.fact(self.follows) if self.follows is not None else None
        return WaitInfo(self.duration, self.on_interrupt, follows)


def held(
    condition: Condition,
    duration: Quantity,
    *,
    on_interrupt: Interrupt = Interrupt.RESET,
    follows: FactRef | None = None,
) -> Held:
    """The condition has held without a break for ``duration``.

    ``on_interrupt`` says what a break does to progress already earned.
    ``follows`` names the fact whose current spell gives the wait its identity,
    so that a later spell starts a new wait and a saved cell can name this one.
    """
    return Held(condition, duration, on_interrupt, follows)


# ----- pure functions ----------------------------------------------------------


class Function[**P, R]:
    """A named pure function, such as a response curve (chapter 7).

    Call it with real values to evaluate it. An author can test it alone. Use
    :meth:`of` to apply it to declared amounts and conditions inside a law. The
    framework then knows exactly which facts the result depends on. Evaluating
    it cannot spend a resource, create a choice or advance a wait.
    """

    def __init__(self, body: Callable[P, R], units_of: str) -> None:
        self.body = body
        self.name = body.__name__
        self.arguments = tuple(inspect.signature(body).parameters)
        if units_of not in self.arguments:
            raise TypeError(f"{self.name} has no argument named {units_of}.")
        self.units_of = units_of

    def __call__(self, *args: P.args, **kwargs: P.kwargs) -> R:
        return self.body(*args, **kwargs)

    def _checked(self, result: object, unit: Unit) -> Quantity:
        """Check a declared call before either evaluator consumes its numerical value."""
        if not isinstance(result, Quantity) or result.unit != unit:
            raise UnitError(
                f"{self.name} must return an amount in {unit}, the unit of {self.units_of}."
            )
        return result

    def of(self, *arguments: Amount | Condition | Quantity) -> Amount:
        """Apply the function to declared inputs. The result is an amount a law can use."""
        if len(arguments) != len(self.arguments):
            raise TypeError(
                f"{self.name} takes {len(self.arguments)} arguments: {', '.join(self.arguments)}."
            )
        lifted = tuple(Constant(a) if isinstance(a, Quantity) else a for a in arguments)
        return Applied(self, lifted)


def function[**P, R](*, units_of: str) -> Callable[[Callable[P, R]], Function[P, R]]:
    """Declare a pure function. ``units_of`` names the argument whose unit the result has."""

    def declare(body: Callable[P, R]) -> Function[P, R]:
        return Function(body, units_of)

    return declare


class Applied(Amount):
    """A pure function applied to declared amounts and conditions."""

    def __init__(
        self, function: Function[..., Any], arguments: tuple[Amount | Condition, ...]
    ) -> None:
        self.function, self.arguments = function, arguments
        governing = arguments[function.arguments.index(function.units_of)]
        if not isinstance(governing, Amount):
            raise TypeError(f"{function.name} takes its unit from {function.units_of}, an amount.")
        self.unit = governing.unit

    def _text(self, resolve: Resolver) -> str:
        return f"{self.function.name}({', '.join(a._text(resolve) for a in self.arguments)})"

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        for a in self.arguments:
            yield from a._reads(resolve)

    def _parameters(self, resolve: Resolver) -> Iterator[str]:
        for a in self.arguments:
            yield from a._parameters(resolve)

    def _functions(self) -> Iterator[str]:
        yield self.function.name

    def _margins(self, resolve: Resolver) -> Iterator[Margin]:
        for a in self.arguments:
            yield from a._margins(resolve)

    def _affine(self, resolve: Resolver) -> bool:
        return not any(self._reads(resolve))  # what a Python function does is not visible

    def _value(self, snapshot: Snapshot, resolve: Resolver) -> Quantity | None:
        values: list[Quantity | bool] = []
        for a in self.arguments:
            found = (
                a._value(snapshot, resolve)
                if isinstance(a, Amount)
                else a._holds(snapshot, resolve)
            )
            if found is None:
                return None
            values.append(found)
        return self.function._checked(self.function.body(*values), self.unit)

    def _code(self, resolve: Resolver, emit: Emitter) -> str:
        arguments: list[tuple[str, Unit]] = []
        for a in self.arguments:
            if not isinstance(a, Amount):
                raise NotCompiled(f"{self.function.name} is given a condition.")
            arguments.append((a._code(resolve, emit), a.unit))
        return emit.call(self.function, arguments)

    def _linear(self, resolve: Resolver, emit: Emitter) -> Straight:
        arguments: list[tuple[str, Unit]] = []
        for a in self.arguments:
            if not isinstance(a, Amount):
                raise NotCompiled(f"{self.function.name} is given a condition.")
            code, terms = a._linear(resolve, emit)
            if terms:
                raise NotCompiled(f"{self.function.name} reads a chosen unknown. What it does with it is not visible.")
            arguments.append((code, a.unit))
        return emit.call(self.function, arguments), {}

    def _diff(self, resolve: Resolver, emit: Emitter) -> tuple[str, Partials]:
        """What a Python function does is not visible, so its slope in each argument is measured."""
        arguments: list[tuple[str, Unit]] = []
        inner: list[Partials] = []
        for a in self.arguments:
            if not isinstance(a, Amount):
                raise NotCompiled(f"{self.function.name} is given a condition.")
            name, partials = a._diff(resolve, emit)
            arguments.append((name, a.unit))
            inner.append(partials)
        value = emit.let(emit.call(self.function, arguments))
        terms: dict[str, list[str]] = {}
        for which, partials in enumerate(inner):
            if not partials:
                continue
            slope = emit.let(emit.slope_of(self.function, arguments, which))
            for read, through in partials.items():
                terms.setdefault(read, []).append(emit.let(f"{slope} * {through}"))
        return value, {read: _summed(emit, found) for read, found in sorted(terms.items())}


class Baseline(Amount):
    """The rate a flow's own author declared, before any control replaces it."""

    def __init__(self, flow: HasKey, unit: Unit) -> None:
        self.flow, self.unit = flow, unit

    def _text(self, resolve: Resolver) -> str:
        return f"{resolve.name(self.flow)}.baseline"

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        return iter(())

    def _affine(self, resolve: Resolver) -> bool:
        return False  # the baseline is another author's rate, of any form

    def _value(self, snapshot: Snapshot, resolve: Resolver) -> Quantity | None:
        value = snapshot.get(f"{resolve.name(self.flow)}.baseline")
        return value if isinstance(value, Quantity) else None


class UnknownAmount(FactRef, Amount):
    """A value the declared relations must determine."""

    def __init__(
        self,
        key: str | None,
        unit: Unit,
        *,
        start: Quantity | None = None,
        low: Quantity | None = None,
        high: Quantity | None = None,
        port: bool = False,
    ) -> None:
        super().__init__(key, published=True)
        self.unit, self.start, self.low, self.high = unit, start, low, high
        self.port = port

    def _text(self, resolve: Resolver) -> str:
        return resolve.fact(self)

    def _reads(self, resolve: Resolver) -> Iterator[str]:
        yield resolve.fact(self)

    def _value(self, snapshot: Snapshot, resolve: Resolver) -> Quantity | None:
        value = snapshot.get(resolve.fact(self))
        return value if isinstance(value, Quantity) else None

    def _code(self, resolve: Resolver, emit: Emitter) -> str:
        return emit.fact(resolve.fact(self))

    def _diff(self, resolve: Resolver, emit: Emitter) -> tuple[str, Partials]:
        """A chosen unknown is held between choices, so within one it does not move with any amount."""
        return emit.fact(resolve.fact(self)), {}

    def _linear(self, resolve: Resolver, emit: Emitter) -> Straight:
        key = resolve.fact(self)
        return ("0.0", {key: "1.0"}) if emit.chosen(key) else (emit.fact(key), {})

"""Teaching units with exact arithmetic.

The second edition uses a divisible amount ``U`` and a time ``T``. Values such as
5½ U must stay exact, so quantities hold a :class:`~fractions.Fraction`.

A unit mismatch is caught when a declaration is constructed. The type checker
cannot see dimensions.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import overload

Number = int | float | Fraction


class UnitError(TypeError):
    """Two quantities with different units were combined or compared."""


def exact(value: Number) -> Fraction:
    """A number exactly as its author wrote it. ``4.446`` is 4446/1000, not its binary neighbor."""
    if isinstance(value, bool):
        raise TypeError("A truth value is not an amount.")
    return Fraction(str(value)) if isinstance(value, float) else Fraction(value)


_exact = exact


@dataclass(frozen=True)
class Unit:
    """A product of base units raised to whole powers."""

    dims: tuple[tuple[str, int], ...] = ()

    @staticmethod
    def base(symbol: str) -> Unit:
        return Unit(((symbol, 1),))

    def _combine(self, other: Unit, sign: int) -> Unit:
        powers = dict(self.dims)
        for symbol, power in other.dims:
            powers[symbol] = powers.get(symbol, 0) + sign * power
        return Unit(tuple(sorted((s, p) for s, p in powers.items() if p)))

    def __mul__(self, other: Unit) -> Unit:
        return self._combine(other, +1)

    def __truediv__(self, other: Unit) -> Unit:
        return self._combine(other, -1)

    def __rmul__(self, value: Number) -> Quantity:
        return Quantity(_exact(value), self)

    def __rtruediv__(self, value: Number) -> Quantity:
        return Quantity(_exact(value), Unit() / self)

    def __str__(self) -> str:
        top = [s if p == 1 else f"{s}^{p}" for s, p in self.dims if p > 0]
        bottom = [s if p == -1 else f"{s}^{-p}" for s, p in self.dims if p < 0]
        text = "·".join(top) or "1"
        return f"{text}/{'·'.join(bottom)}" if bottom else text


@dataclass(frozen=True)
class Quantity:
    """An exact value with a unit, such as ``2 * U / T``."""

    value: Fraction
    unit: Unit

    def _same_unit(self, other: Quantity, action: str) -> None:
        if self.unit != other.unit:
            raise UnitError(f"Cannot {action} {self} and {other}. The units differ.")

    def __add__(self, other: Quantity) -> Quantity:
        if not isinstance(other, Quantity):
            return NotImplemented
        self._same_unit(other, "add")
        return Quantity(self.value + other.value, self.unit)

    def __sub__(self, other: Quantity) -> Quantity:
        if not isinstance(other, Quantity):
            return NotImplemented
        self._same_unit(other, "subtract")
        return Quantity(self.value - other.value, self.unit)

    @overload
    def __mul__(self, other: Number) -> Quantity: ...
    @overload
    def __mul__(self, other: Unit) -> Quantity: ...
    @overload
    def __mul__(self, other: Quantity) -> Quantity: ...
    def __mul__(self, other: Number | Unit | Quantity) -> Quantity:
        if isinstance(other, Unit):
            return Quantity(self.value, self.unit * other)
        if isinstance(other, Quantity):
            return Quantity(self.value * other.value, self.unit * other.unit)
        if not isinstance(other, (int, float, Fraction)):
            return NotImplemented
        return Quantity(self.value * _exact(other), self.unit)

    def __rmul__(self, other: Number) -> Quantity:
        return Quantity(self.value * _exact(other), self.unit)

    @overload
    def __truediv__(self, other: Number) -> Quantity: ...
    @overload
    def __truediv__(self, other: Unit) -> Quantity: ...
    @overload
    def __truediv__(self, other: Quantity) -> Quantity: ...
    def __truediv__(self, other: Number | Unit | Quantity) -> Quantity:
        if isinstance(other, Unit):
            return Quantity(self.value, self.unit / other)
        if isinstance(other, Quantity):
            return Quantity(self.value / other.value, self.unit / other.unit)
        if not isinstance(other, (int, float, Fraction)):
            return NotImplemented
        return Quantity(self.value / _exact(other), self.unit)

    def __rtruediv__(self, other: Number) -> Quantity:
        """A number over a quantity, as in ``1 / (14 * U * T)``."""
        if isinstance(other, bool) or not isinstance(other, (int, float, Fraction)):
            return NotImplemented
        return Quantity(_exact(other) / self.value, Unit() / self.unit)

    def __neg__(self) -> Quantity:
        return Quantity(-self.value, self.unit)

    def __lt__(self, other: Quantity) -> bool:
        self._same_unit(other, "compare")
        return self.value < other.value

    def __le__(self, other: Quantity) -> bool:
        self._same_unit(other, "compare")
        return self.value <= other.value

    def __gt__(self, other: Quantity) -> bool:
        self._same_unit(other, "compare")
        return self.value > other.value

    def __ge__(self, other: Quantity) -> bool:
        self._same_unit(other, "compare")
        return self.value >= other.value

    def __str__(self) -> str:
        return f"{self.value}{_suffix(self.unit)}"


def _suffix(unit: Unit) -> str:
    """A unit as it follows a number: `` U/T``, and `` /s`` for a unit with nothing on top."""
    if not unit.dims:
        return ""
    text = str(unit)
    return f" {text[1:]}" if text.startswith("1/") else f" {text}"


def plain(value: Quantity | Fraction, places: int = 0) -> str:
    """A value as a reader would write it: a decimal when exact, a fraction otherwise.

    With ``places``, round to that many decimal places.
    """
    number = value.value if isinstance(value, Quantity) else value
    suffix = _suffix(value.unit) if isinstance(value, Quantity) else ""
    if places:
        return f"{float(number):.{places}f}{suffix}"
    remainder = number.denominator
    for factor in (2, 5):
        while remainder % factor == 0:
            remainder //= factor
    if remainder != 1:
        return f"{number}{suffix}"
    digits = 0
    while (number * 10**digits).denominator != 1:
        digits += 1
    return f"{float(number):.{digits}f}{suffix}"


U = Unit.base("U")
"""The edition's divisible teaching amount."""

T = Unit.base("T")
"""The edition's teaching time."""

TIME_UNITS: tuple[Unit, ...] = ()
"""Units of time. A rate is an amount divided by one of these."""

each = Unit()
"""The unit of a whole count, such as ``3 * each`` occupied sites."""

amol = Unit.base("amol")
s = Unit.base("s")
TIME_UNITS = (T, s)


def per_time(amount: Unit, rate: Unit) -> bool:
    """Whether ``rate`` is ``amount`` divided by a unit of time."""
    return any(rate == amount / time for time in TIME_UNITS)


def unit(symbol: str) -> Unit:
    """Declare a base unit, such as an abstract length or force used in one example."""
    return Unit.base(symbol)


def time_unit(symbol: str) -> Unit:
    """Declare a unit of time, such as a millisecond. A rate may then be an amount divided by it.

    No conversion between two units of time is declared. One run uses one unit of time.
    """
    global TIME_UNITS
    made = Unit.base(symbol)
    if made not in TIME_UNITS:
        TIME_UNITS = (*TIME_UNITS, made)
    return made


def is_time(candidate: Unit) -> bool:
    """Whether a unit was declared as a unit of time."""
    return candidate in TIME_UNITS

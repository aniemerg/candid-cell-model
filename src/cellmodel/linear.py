"""What a set of balances determines, when each is linear in the unknowns.

Chapter 19 asks an interface to keep three outcomes apart: a proven conflict,
several answers, and a computation that did not finish. This module decides
the first two exactly for linear balances, with fractions. Anything else is
reported as unresolved. It solves relations at one state. The engine calls it
at every evaluation to recover the unknowns that have no law of their own.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction

from cellmodel.answers import Answer, Bounded, Inconsistent, Known, Unresolved
from cellmodel.description import Unknown
from cellmodel.units import Quantity, Unit

Probe = Callable[[Mapping[str, Quantity]], Quantity | None]


@dataclass(frozen=True)
class Free:
    """An unknown with no supplied value, and any bounds its author stated."""

    key: str
    unit: Unit
    low: Quantity | None = None
    high: Quantity | None = None


def _affine(probe: Probe, free: Sequence[Free]) -> tuple[Fraction, list[Fraction]] | None:
    """The constant and coefficients of a probe, or ``None`` if it is not linear."""

    def at(values: Sequence[int]) -> Fraction | None:
        found = probe({f.key: Quantity(Fraction(v), f.unit) for f, v in zip(free, values)})
        return None if found is None else found.value

    zero = at([0] * len(free))
    if zero is None:
        return None
    coefficients: list[Fraction] = []
    for i in range(len(free)):
        one = at([1 if j == i else 0 for j in range(len(free))])
        if one is None:
            return None
        coefficients.append(one - zero)
    check = at([2 + i for i in range(len(free))])
    expected = zero + sum((c * (2 + i) for i, c in enumerate(coefficients)), Fraction(0))
    return (zero, coefficients) if check == expected else None


def _conflict(balances: Mapping[str, Probe], free: Sequence[Free]) -> bool:
    """Whether no values of the unknowns satisfy these balances. Bounds are not considered."""
    rows = [found for probe in balances.values() if (found := _affine(probe, free)) is not None]
    system = [(list(coefficients), -constant) for constant, coefficients in rows]
    for column in range(len(free)):
        pivot = next((r for r in system if r[0][column] != 0), None)
        if pivot is None:
            continue
        system.remove(pivot)
        system = [
            (
                [a - row[0][column] / pivot[0][column] * b for a, b in zip(row[0], pivot[0])],
                row[1] - row[0][column] / pivot[0][column] * pivot[1],
            )
            for row in system
        ]
    return any(right != 0 for _, right in system)


def _core(balances: Mapping[str, Probe], free: Sequence[Free]) -> tuple[str, ...]:
    """A smallest set of the balances that already conflict. Removing any one resolves it."""
    core = dict(balances)
    for name in list(core):
        trial = {k: v for k, v in core.items() if k != name}
        if _conflict(trial, free):
            core = trial
    return tuple(core)


def solve(
    asked: Probe,
    unit: Unit,
    balances: Mapping[str, Probe],
    free: Sequence[Free],
) -> Answer[Quantity]:
    """The value of ``asked`` in every state that satisfies all the balances."""
    rows: list[tuple[list[Fraction], Fraction]] = []
    for name, probe in balances.items():
        found = _affine(probe, free)
        if found is None:
            return Unresolved(f"{name} is not linear in the unknowns. It needs a solver.")
        constant, coefficients = found
        rows.append((coefficients, -constant))
    question = _affine(asked, free)
    if question is None:
        return Unresolved("The question is not linear in the unknowns. It needs a solver.")

    # Gaussian elimination to reduced row echelon form, exactly.
    n = len(free)
    reduced: list[tuple[list[Fraction], Fraction]] = []
    pivots: list[int] = []
    for column in range(n):
        pivot = next((r for r in rows if r[0][column] != 0), None)
        if pivot is None:
            continue
        rows.remove(pivot)
        scale = pivot[0][column]
        lead = ([c / scale for c in pivot[0]], pivot[1] / scale)

        def clear(row: tuple[list[Fraction], Fraction]) -> tuple[list[Fraction], Fraction]:
            factor = row[0][column]
            return ([a - factor * b for a, b in zip(row[0], lead[0])], row[1] - factor * lead[1])

        rows = [clear(r) for r in rows]
        reduced = [clear(r) for r in reduced] + [lead]
        pivots.append(column)
    if any(right != 0 for _, right in rows):
        return Inconsistent(_core(balances, free))

    # Express every unknown through the unknowns no balance pins down.
    loose = [c for c in range(n) if c not in pivots]
    offset = [Fraction(0)] * n
    slope = [[Fraction(0)] * len(loose) for _ in range(n)]
    for k, column in enumerate(loose):
        slope[column][k] = Fraction(1)
    for (coefficients, right), column in zip(reduced, pivots):
        offset[column] = right
        for k, other in enumerate(loose):
            slope[column][k] = -coefficients[other]
    base, weights = question
    value = base + sum((w * c for w, c in zip(weights, offset)), Fraction(0))
    along = [
        sum((w * slope[i][k] for i, w in enumerate(weights)), Fraction(0)) for k in range(len(loose))
    ]
    if all(a == 0 for a in along):
        return Known(Quantity(value, unit))
    if len(loose) > 1:
        return Unresolved(
            "Several unknowns stay free. Finding the range of the answer needs an optimization."
        )

    # One free direction. The stated bounds of every unknown limit how far it can go.
    low: Fraction | None = None
    high: Fraction | None = None
    for i, unknown in enumerate(free):
        step = slope[i][0]
        if step == 0:
            continue
        for bound, is_low in ((unknown.low, True), (unknown.high, False)):
            if bound is None:
                continue
            t = (bound.value - offset[i]) / step
            if (step > 0) == is_low:
                low = t if low is None else max(low, t)
            else:
                high = t if high is None else min(high, t)
    if low is None or high is None:
        return Unknown(
            "The balances leave it free and no bounds limit it.",
            "One more relation, or bounds on the unknowns.",
        )
    if low > high:
        return Inconsistent(tuple(balances))
    ends = sorted((value + along[0] * low, value + along[0] * high))
    return Bounded(Quantity(ends[0], unit), Quantity(ends[1], unit))


def determined(
    balances: Mapping[str, Probe], free: Sequence[Free]
) -> dict[str, Quantity] | Inconsistent | Unresolved:
    """Every unknown the balances pin to one value, found in one elimination.

    An unknown left free by the balances is absent from the result. The engine
    calls this at every evaluation, so it does the elimination once for all
    the unknowns.
    """
    rows: list[tuple[list[Fraction], Fraction]] = []
    for name, probe in balances.items():
        found = _affine(probe, free)
        if found is None:
            return Unresolved(f"{name} is not linear in the unknowns. It needs a solver.")
        constant, coefficients = found
        rows.append((coefficients, -constant))
    n = len(free)
    reduced: list[tuple[list[Fraction], Fraction]] = []
    pivots: list[int] = []
    for column in range(n):
        pivot = next((r for r in rows if r[0][column] != 0), None)
        if pivot is None:
            continue
        rows.remove(pivot)
        scale = pivot[0][column]
        lead = ([c / scale for c in pivot[0]], pivot[1] / scale)

        def clear(
            row: tuple[list[Fraction], Fraction],
            lead: tuple[list[Fraction], Fraction] = lead,
            column: int = column,
        ) -> tuple[list[Fraction], Fraction]:
            factor = row[0][column]
            return ([a - factor * b for a, b in zip(row[0], lead[0])], row[1] - factor * lead[1])

        rows = [clear(r) for r in rows]
        reduced = [clear(r) for r in reduced] + [lead]
        pivots.append(column)
    if any(right != 0 for _, right in rows):
        return Inconsistent(_core(balances, free))
    loose = [c for c in range(n) if c not in pivots]
    out: dict[str, Quantity] = {}
    for (coefficients, right), column in zip(reduced, pivots):
        if all(coefficients[other] == 0 for other in loose):
            out[free[column].key] = Quantity(right, free[column].unit)
    return out

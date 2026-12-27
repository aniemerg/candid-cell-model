"""What a set of balances determines, when each is linear in the unknowns.

Chapter 19 asks an interface to keep three outcomes apart: a proven conflict,
several answers, and a computation that did not finish. This module decides
the first two exactly for linear balances, with fractions. Anything else is
reported as unresolved. It solves relations at one state. The engine calls it
at every evaluation to recover the unknowns that have no law of their own.

Where an author publishes an objective, the answer is taken over the states
that do best by it. Chapter 10 asks that what the objective does not settle
stays a range, so nothing here returns the first best state it finds.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction

from cellmodel.answers import Answer, Bounded, Inconsistent, Known, Unresolved
from cellmodel.description import AimDecl, Unknown
from cellmodel.expr import is_affine_in
from cellmodel.units import Quantity, Unit

Probe = Callable[[Mapping[str, Quantity]], Quantity | None]


@dataclass(frozen=True)
class Free:
    """An unknown with no supplied value, and any bounds its author stated."""

    key: str
    unit: Unit
    low: Quantity | None = None
    high: Quantity | None = None

    def allows(self, value: Fraction) -> bool:
        return (self.low is None or self.low.value <= value) and (
            self.high is None or value <= self.high.value
        )


@dataclass(frozen=True)
class Aim:
    """One published aim: make ``probe`` as large, or as small, as the balances and bounds allow."""

    declaration: AimDecl
    probe: Probe


Row = tuple[list[Fraction], Fraction]
"""Coefficients of the unknowns, and what they add up to."""


class _Region:
    """The states that satisfy linear balances and the stated bounds, as an exact simplex tableau.

    Every unknown is written through columns that cannot be negative, so
    ``x = shift + sum(sign * column)``. Each row then reads
    ``sum(a * column) = right`` with ``right`` not negative. Pivots follow
    Bland's rule, so the search always ends. The tableau stays at the last
    best state, and ``keep_best`` then removes every state that does worse.
    """

    def __init__(self, rows: Sequence[Row], free: Sequence[Free]) -> None:
        self.shift: list[Fraction] = []
        self.parts: list[list[tuple[int, int]]] = []
        capped: list[tuple[int, Fraction]] = []
        width = 0
        self.feasible = True
        for unknown in free:
            low = None if unknown.low is None else unknown.low.value
            high = None if unknown.high is None else unknown.high.value
            if low is not None:
                self.shift.append(low)
                self.parts.append([(width, 1)])
                if high is not None:
                    self.feasible = self.feasible and low <= high
                    capped.append((width, high - low))
                width += 1
            elif high is not None:
                self.shift.append(high)
                self.parts.append([(width, -1)])
                width += 1
            else:
                self.shift.append(Fraction(0))
                self.parts.append([(width, 1), (width + 1, -1)])
                width += 2
        self.table: list[list[Fraction]] = []
        self.basis: list[int] = []
        self.reduced: list[Fraction] = []
        if not self.feasible:
            self.alive: list[bool] = []
            return

        # Columns: the unknowns' parts, one slack for each upper bound, one artificial for each balance.
        total = width + len(capped) + len(rows)
        artificial = width + len(capped)
        for k, (column, room) in enumerate(capped):
            line = [Fraction(0)] * (total + 1)
            line[column] = Fraction(1)
            line[width + k] = Fraction(1)
            line[-1] = room
            self.table.append(line)
            self.basis.append(width + k)
        for k, (coefficients, right) in enumerate(rows):
            line = [Fraction(0)] * (total + 1)
            for i, a in enumerate(coefficients):
                if a == 0:
                    continue
                right -= a * self.shift[i]
                for column, sign in self.parts[i]:
                    line[column] += a * sign
            line[-1] = right
            if right < 0:
                line = [-a for a in line]
            line[artificial + k] = Fraction(1)
            self.table.append(line)
            self.basis.append(artificial + k)
        self.alive = [True] * total

        # First find any state at all: drive every artificial column to nothing.
        short = self._least([Fraction(0)] * artificial + [Fraction(1)] * len(rows))
        if short != 0:
            self.feasible = False
            return
        kept: list[int] = []
        for r in range(len(self.table)):
            if self.basis[r] < artificial:
                kept.append(r)
                continue
            other = next((j for j in range(artificial) if self.table[r][j] != 0), None)
            if other is not None:  # the artificial sits at nothing, so this pivot moves no value
                self._pivot(r, other)
                kept.append(r)
            # Otherwise the row repeats the others and says nothing more.
        self.table = [self.table[r] for r in kept]
        self.basis = [self.basis[r] for r in kept]
        for j in range(artificial, total):
            self.alive[j] = False

    def _pivot(self, r: int, column: int) -> None:
        scale = self.table[r][column]
        lead = [a / scale if a != 0 else a for a in self.table[r]]
        self.table[r] = lead
        for other, line in enumerate(self.table):
            factor = line[column]
            if other == r or factor == 0:
                continue
            self.table[other] = [a - factor * b if b != 0 else a for a, b in zip(line, lead)]
        self.basis[r] = column

    def _least(self, cost: list[Fraction]) -> Fraction | None:
        """The smallest value of ``cost`` over the region, or ``None`` if nothing limits it."""
        reduced = list(cost)
        value = Fraction(0)
        for r, column in enumerate(self.basis):
            price = cost[column]
            if price == 0:
                continue
            line = self.table[r]
            for j in range(len(reduced)):
                if line[j] != 0:
                    reduced[j] -= price * line[j]
            value += price * line[-1]
        while True:
            enter = next((j for j, d in enumerate(reduced) if d < 0 and self.alive[j]), None)
            if enter is None:
                self.reduced = reduced
                return value
            chosen: tuple[Fraction, int, int] | None = None
            for r, line in enumerate(self.table):
                if line[enter] > 0:
                    candidate = (line[-1] / line[enter], self.basis[r], r)
                    if chosen is None or candidate < chosen:
                        chosen = candidate
            if chosen is None:
                return None
            leave = chosen[2]
            self._pivot(leave, enter)
            factor = reduced[enter]
            lead = self.table[leave]
            for j in range(len(reduced)):
                if lead[j] != 0:
                    reduced[j] -= factor * lead[j]
            value += factor * lead[-1]

    def extreme(self, weights: Sequence[Fraction], most: bool) -> Fraction | None:
        """The largest or smallest value of ``sum(weights * unknowns)``, or ``None`` if unlimited."""
        cost = [Fraction(0)] * len(self.alive)
        offset = Fraction(0)
        for i, w in enumerate(weights):
            if w == 0:
                continue
            offset += w * self.shift[i]
            for column, sign in self.parts[i]:
                cost[column] += (-w if most else w) * sign
        found = self._least(cost)
        if found is None:
            return None
        return offset - found if most else offset + found

    def keep_best(self) -> None:
        """Keep only the states that do as well as the one just found.

        A column with a positive reduced cost makes the last aim worse as soon
        as it leaves zero. Every other state does exactly as well. Holding
        those columns at zero is therefore the whole set of best states.
        """
        basic = set(self.basis)
        for j, d in enumerate(self.reduced):
            if d > 0 and j not in basic:
                self.alive[j] = False


def _rows(
    balances: Mapping[str, Probe], free: Sequence[Free]
) -> list[Row] | Unresolved:
    rows: list[Row] = []
    for name, probe in balances.items():
        found = _affine(probe, free)
        if found is None:
            return Unresolved(f"{name} is not linear in the unknowns. It needs a solver.")
        constant, coefficients = found
        rows.append((coefficients, -constant))
    return rows


def _best(
    rows: Sequence[Row], free: Sequence[Free], aims: Sequence[Aim], names: tuple[str, ...]
) -> _Region | Inconsistent | Unresolved | Unknown:
    """The states that satisfy the balances and bounds and do best by each aim in turn."""
    lines: list[list[Fraction]] = []
    keys = {unknown.key for unknown in free}
    for aim in aims:
        # Sampling recovers exact coefficients only after the symbolic form is known to be affine.
        found = _affine(aim.probe, free) if is_affine_in(aim.declaration, keys) else None
        if found is None:
            return Unresolved(f"{aim.declaration.text} is not linear in the unknowns. It needs a solver.")
        lines.append(found[1])
    region = _Region(rows, free)
    if not region.feasible:
        return Inconsistent(names)
    for aim, weights in zip(aims, lines):
        if region.extreme(weights, aim.declaration.most) is None:
            return Unknown(
                f"Nothing limits how {'large' if aim.declaration.most else 'small'} {aim.declaration.text} can be.",
                "A bound on an unknown it reads, or one more balance.",
            )
        region.keep_best()
    return region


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


def _between(
    question: tuple[Fraction, list[Fraction]],
    unit: Unit,
    rows: Sequence[Row],
    free: Sequence[Free],
    aims: Sequence[Aim],
    names: tuple[str, ...],
) -> Answer[Quantity]:
    """The least and the most the question can be over the best states."""
    region = _best(rows, free, aims, names)
    if not isinstance(region, _Region):
        return region
    base, weights = question
    low = region.extreme(weights, most=False)
    high = region.extreme(weights, most=True)
    if low is None or high is None:
        return Unknown(
            "The balances leave it free and no bounds limit it.",
            "One more relation, or bounds on the unknowns.",
        )
    if low == high:
        return Known(Quantity(base + low, unit))
    return Bounded(Quantity(base + low, unit), Quantity(base + high, unit))


def solve(
    asked: Probe,
    unit: Unit,
    balances: Mapping[str, Probe],
    free: Sequence[Free],
    aims: Sequence[Aim] = (),
) -> Answer[Quantity]:
    """The value of ``asked`` in every state that satisfies all the balances.

    With aims, in every such state that also does best by each aim in turn.
    """
    found_rows = _rows(balances, free)
    if isinstance(found_rows, Unresolved):
        return found_rows
    rows = found_rows
    stated = list(rows)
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
    loose = [c for c in range(n) if c not in pivots]
    if aims or len(loose) > 1:
        return _between(question, unit, stated, free, aims, tuple(balances))

    # At most one free direction. Even a constant answer requires a feasible state.
    offset = [Fraction(0)] * n
    slope = [Fraction(0)] * n
    if loose:
        slope[loose[0]] = Fraction(1)
    for (coefficients, right), column in zip(reduced, pivots):
        offset[column] = right
        if loose:
            slope[column] = -coefficients[loose[0]]
    base, weights = question
    value = base + sum((w * c for w, c in zip(weights, offset)), Fraction(0))
    along = sum((w * c for w, c in zip(weights, slope)), Fraction(0))

    low: Fraction | None = None
    high: Fraction | None = None
    for i, unknown in enumerate(free):
        step = slope[i]
        if step == 0:
            if not unknown.allows(offset[i]):
                return Inconsistent(tuple(balances))
            continue
        for bound, is_low in ((unknown.low, True), (unknown.high, False)):
            if bound is None:
                continue
            t = (bound.value - offset[i]) / step
            if (step > 0) == is_low:
                low = t if low is None else max(low, t)
            else:
                high = t if high is None else min(high, t)
    if low is not None and high is not None and low > high:
        return Inconsistent(tuple(balances))
    if along == 0:
        return Known(Quantity(value, unit))
    if low is None or high is None:
        return Unknown(
            "The balances leave it free and no bounds limit it.",
            "One more relation, or bounds on the unknowns.",
        )
    ends = sorted((value + along * low, value + along * high))
    return Bounded(Quantity(ends[0], unit), Quantity(ends[1], unit))


def determined(
    balances: Mapping[str, Probe], free: Sequence[Free], aims: Sequence[Aim] = ()
) -> dict[str, Quantity] | Inconsistent | Unresolved:
    """Every unknown the balances pin to one value, found in one elimination.

    An unknown left free by the balances is absent from the result. The engine
    calls this at every evaluation, so it does the elimination once for all
    the unknowns. With aims, an unknown that has one value in every best
    state is pinned too. One that the aims leave a range for stays absent.
    """
    found_rows = _rows(balances, free)
    if isinstance(found_rows, Unresolved):
        return found_rows
    rows = found_rows
    stated = list(rows)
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
    if not aims:
        # The bounds can conflict even if none of the remaining coordinates
        # is individually pinned. Preserve the fast path for a unique state.
        if len(out) == n:
            if any(not f.allows(out[f.key].value) for f in free):
                return Inconsistent(tuple(balances))
        elif any(f.low is not None or f.high is not None for f in free):
            if not _Region(stated, free).feasible:
                return Inconsistent(tuple(balances))
        return out

    # What the balances leave free may still have one value in every best state.
    region = _best(stated, free, aims, tuple(balances))
    if isinstance(region, Unknown):
        return Unresolved(region.reason)
    if not isinstance(region, _Region):
        return region
    for i, unknown in enumerate(free):
        if unknown.key in out:
            continue
        weights = [Fraction(int(j == i)) for j in range(n)]
        high = region.extreme(weights, most=True)
        low = None if high is None else region.extreme(weights, most=False)
        if low is not None and low == high:
            out[unknown.key] = Quantity(low, unknown.unit)
    return out

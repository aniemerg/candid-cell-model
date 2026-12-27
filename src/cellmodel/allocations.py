"""Exact joint counts for a small, explicitly bounded question about balances."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from itertools import product
from types import MappingProxyType
from typing import Protocol

from cellmodel.answers import Inconsistent, Known, Unknown, Unresolved
from cellmodel.description import FactDecl, FactKind
from cellmodel.model import BalanceUnavailable, KeyLike, Run, Settings, key_of
from cellmodel.units import Quantity, UnitError, each

__all__ = ["Allocations", "whole_allocations"]


class Domains(Protocol):
    """One finite range per variable, keyed by declaration or by name."""

    def items(self) -> Iterable[tuple[KeyLike, range]]: ...


def _within(fact: FactDecl, value: Quantity) -> bool:
    if value.unit != fact.unit:
        raise UnitError(f"{fact.key} requires a value in {fact.unit}.")
    above_minimum = fact.low is None or fact.low <= value
    below_maximum = fact.high is None or value <= fact.high
    return above_minimum and below_maximum


@dataclass(frozen=True)
class Allocations:
    """Every labelled allocation that fits. Each row can be passed to Run.residuals."""

    rows: tuple[Mapping[str, Quantity], ...]

    def counts(self, what: KeyLike) -> tuple[int, ...]:
        """The attainable counts in increasing order. Gaps remain gaps."""
        key = key_of(what)
        return tuple(sorted({int(row[key].value) for row in self.rows}))

    def for_count(self, what: KeyLike, count: int) -> tuple[Mapping[str, Quantity], ...]:
        """All witnesses to one count. An empty tuple rules it out in these domains."""
        key = key_of(what)
        wanted = count * each
        return tuple(row for row in self.rows if row[key] == wanted)


def _choices(
    facts: Mapping[str, FactDecl], domains: Domains, given: Settings | None
) -> dict[str, range]:
    """Resolve keys once. Represent a fixed count as a one-element range."""
    choices: dict[str, range] = {}

    def include(what: KeyLike, values: range) -> None:
        key = key_of(what)
        fact = facts.get(key)
        if fact is None or fact.kind is not FactKind.UNKNOWN or fact.unit != each:
            raise ValueError(f"{key} must be a declared variable measured in each.")
        if key in choices:
            raise ValueError(f"{key} was supplied twice.")
        if not isinstance(values, range):
            raise TypeError(f"{key} needs a finite range of counts.")
        if values and min(values[0], values[-1]) < 0:
            raise ValueError(f"{key} cannot have a negative count.")
        choices[key] = values

    for what, values in domains.items():
        include(what, values)
    if given is not None:
        for what, fixed in given.items():
            if not isinstance(fixed, Quantity) or fixed.unit != each or fixed.value % 1:
                raise ValueError(f"{key_of(what)} needs a whole quantity in each.")
            n = int(fixed.value)
            include(what, range(n, n + 1))
    if not choices:
        raise ValueError("Supply at least one count to check.")
    return choices


def whole_allocations(
    plan: Run,
    domains: Domains,
    *,
    given: Settings | None = None,
    max_candidates: int = 100_000,
) -> Known[Allocations] | Unknown | Inconsistent | Unresolved:
    """Enumerate nonnegative whole counts for variables measured in each.

    Supply ranges to search and optional fixed whole quantities in given.
    These override opening values just as in Run.residuals. Other inputs
    retain their supplied values. Each row respects the variables' declared
    bounds and every balance active in that row.

    The limit applies to the product of the requested ranges before filtering.
    Missing inputs give Unknown. An excessive or undefined search gives
    Unresolved. Inconsistent means no row fits within the supplied domains.
    """
    if type(max_candidates) is not int or max_candidates < 1:
        raise ValueError("max_candidates must be a positive integer.")
    facts = plan.model.facts()
    choices = _choices(facts, domains, given)

    # A variable left at its opening value still has to respect its bounds.
    # It retains its original unit and can be fractional.
    for key, opening in plan.state().items():
        fact = facts.get(key)
        if key in choices or fact is None or fact.kind is not FactKind.UNKNOWN:
            continue
        if isinstance(opening, Quantity) and not _within(fact, opening):
            return Inconsistent((f"{key} starts at {opening}", f"declared bounds of {key}"))

    # product() first materializes its inputs, even when one range is empty.
    for key, values in choices.items():
        if not values:
            return Inconsistent((f"{key} has an empty domain",))
    size = 1
    try:
        for values in choices.values():
            size *= len(values)
            if size > max_candidates:
                return Unresolved(f"More than {max_candidates} candidates to check.")
    except OverflowError:
        return Unresolved("A count range is too large to enumerate.")

    pools: list[tuple[Quantity, ...]] = []
    for key, values in choices.items():
        amounts = (n * each for n in values)
        pool = tuple(q for q in amounts if _within(facts[key], q))
        if not pool:
            return Inconsistent((f"{key} in {values}", f"declared bounds of {key}"))
        pools.append(pool)

    rows: list[Mapping[str, Quantity]] = []
    for candidate in product(*pools):
        row = dict(zip(choices, candidate, strict=True))
        try:
            residuals = plan.residuals(row)
        except BalanceUnavailable as error:
            if error.missing:
                return Unknown(str(error), ", ".join(error.missing))
            return Unresolved(str(error))
        if all(residual.value == 0 for residual in residuals.values()):
            rows.append(MappingProxyType(row))
    if not rows:
        requested = tuple(f"{key} in {values}" for key, values in choices.items())
        return Inconsistent((*requested, f"bounds and balances of {plan.label}"))
    return Known(Allocations(tuple(rows)))

"""Exact chances over a finite set of outcomes (chapter 9).

A choice is drawn once for a stated occasion. Where a later choice depends on
an earlier one, :meth:`Chance.then` binds the earlier outcome first, so the
structure of the composition is the scope of the draw. Probabilities are exact
fractions, found by listing every joint outcome. No clock runs.
"""

from __future__ import annotations

from collections.abc import Callable, Hashable, Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction

__all__ = ["Chance", "certain", "independently", "uniform", "weighted"]


@dataclass(frozen=True)
class Chance[V: Hashable]:
    """Mutually exclusive outcomes and the chance of each."""

    outcomes: tuple[tuple[V, Fraction], ...]

    def probability(self, of: Callable[[V], bool]) -> Fraction:
        """The chance that the outcome meets a condition."""
        return sum((p for v, p in self.outcomes if of(v)), Fraction(0))

    def then[W: Hashable](self, following: Callable[[V], Chance[W]]) -> Chance[W]:
        """Draw this first, then a choice that may depend on what was drawn."""
        merged: dict[W, Fraction] = {}
        for value, p in self.outcomes:
            for later, q in following(value).outcomes:
                merged[later] = merged.get(later, Fraction(0)) + p * q
        return Chance(tuple(merged.items()))

    def map[W: Hashable](self, consequence: Callable[[V], W]) -> Chance[W]:
        """Describe each outcome differently. Two descriptions of one outcome share its chance."""
        return self.then(lambda value: certain(consequence(value)))


def certain[V: Hashable](value: V) -> Chance[V]:
    return Chance(((value, Fraction(1)),))


def weighted[V: Hashable](weights: Mapping[V, int | Fraction]) -> Chance[V]:
    """Outcomes in proportion to their weights."""
    total = sum((Fraction(w) for w in weights.values()), Fraction(0))
    if total <= 0 or any(w < 0 for w in weights.values()):
        raise ValueError("Weights must be nonnegative and sum to more than zero.")
    return Chance(tuple((v, Fraction(w) / total) for v, w in weights.items() if w))


def uniform[V: Hashable](values: Iterable[V]) -> Chance[V]:
    """One of these, each equally likely. Each must be a distinct physical alternative."""
    listed = list(values)
    if len(set(listed)) != len(listed):
        raise ValueError("The same alternative was listed twice. It would be favored.")
    return weighted({v: 1 for v in listed})


def independently[K: Hashable, V: Hashable](
    each: Mapping[K, Chance[V]],
) -> Chance[tuple[tuple[K, V], ...]]:
    """A separate draw for every key. No draw affects another."""
    joint: Chance[tuple[tuple[K, V], ...]] = certain(())
    for key, chance in each.items():

        def extend(
            so_far: tuple[tuple[K, V], ...], key: K = key, chance: Chance[V] = chance
        ) -> Chance[tuple[tuple[K, V], ...]]:
            return chance.map(lambda value: (*so_far, (key, value)))

        joint = joint.then(extend)
    return joint

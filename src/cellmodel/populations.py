"""Copies counted by several conditions jointly (chapter 4).

A class is the set of conditions a copy meets. Within a class the model
promises that exchanging two anonymous copies changes no future rule and no
requested answer. A copy that someone needs to follow keeps its name.
"""

from __future__ import annotations

from collections.abc import Collection, Iterable, Mapping
from dataclasses import dataclass, field
from fractions import Fraction

from cellmodel.answers import Known

__all__ = ["Population"]

Class = frozenset[str]


@dataclass(frozen=True)
class Population:
    """How many copies are in each joint class, and which copies are still named."""

    of: str
    by: tuple[str, ...]
    counts: Mapping[Class, int]
    named: Mapping[str, Class] = field(default_factory=dict)
    """Copies kept as individuals. They are a subset of the counts, never extra copies."""

    def __post_init__(self) -> None:
        for cls, n in self.counts.items():
            if not cls <= set(self.by):
                raise ValueError(f"{sorted(cls)} names a condition that is not counted.")
            if n < 0:
                raise ValueError("A class cannot hold a negative number of copies.")
        for cls in set(self.named.values()):
            if self._named_in(cls) > self.counts.get(cls, 0):
                raise ValueError(f"More copies are named in {sorted(cls)} than the class holds.")

    @staticmethod
    def counting(
        of: str,
        *,
        by: Iterable[str],
        copies: Mapping[str, Collection[str]],
        keep: Iterable[str] = (),
    ) -> Population:
        """Count named copies into joint classes, keeping references only to those in ``keep``."""
        counts: dict[Class, int] = {}
        for met in copies.values():
            counts[frozenset(met)] = counts.get(frozenset(met), 0) + 1
        return Population(of, tuple(by), counts, {name: frozenset(copies[name]) for name in keep})

    def _named_in(self, cls: Class) -> int:
        return sum(1 for held in self.named.values() if held == cls)

    def total(self) -> int:
        return sum(self.counts.values())

    def number(self, *meeting: str) -> Known[int]:
        """How many copies meet all of these conditions at once."""
        wanted = set(meeting)
        if not wanted <= set(self.by):
            raise ValueError(f"{sorted(wanted - set(self.by))} was not counted.")
        return Known(sum(n for cls, n in self.counts.items() if wanted <= cls))

    def move_one(
        self, *, frm: Collection[str], to: Collection[str], copy: str | None = None
    ) -> Population:
        """What follows if one copy changes class. Name the copy if it is one kept by name."""
        source, target = frozenset(frm), frozenset(to)
        if self.counts.get(source, 0) < 1:
            raise ValueError(f"No copy is in the class {sorted(source)}.")
        named = dict(self.named)
        if copy is not None:
            if named.get(copy) != source:
                raise ValueError(f"{copy} is not a named copy in {sorted(source)}.")
            named[copy] = target
        elif self._named_in(source) == self.counts[source]:
            raise ValueError(f"Every copy in {sorted(source)} is named. Say which one changes.")
        counts = dict(self.counts)
        counts[source] -= 1
        counts[target] = counts.get(target, 0) + 1
        return Population(self.of, self.by, {c: n for c, n in counts.items() if n}, named)

    def chance_by_class(self) -> dict[Class, Fraction]:
        """The chance that a copy chosen uniformly among the physical copies is in each class.

        It weights a class by the copies it holds. Splitting a class into two
        identical descriptions leaves the chance of each physical copy unchanged.
        """
        total = self.total()
        return {cls: Fraction(n, total) for cls, n in self.counts.items() if n}

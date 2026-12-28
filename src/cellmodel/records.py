"""Questions about a supplied record.

A record is a tuple of typed rows: crossings, contacts, entries. A question is
an ordinary typed function over it. Nothing here advances time. The rows were
supplied, and counting them changes nothing.
"""

from __future__ import annotations

from collections.abc import Callable, Hashable, Iterable, Mapping
from dataclasses import dataclass
from types import MappingProxyType

from cellmodel.answers import Bounded, Inconsistent, Known, Unknown

__all__ = ["count", "distinct", "identities", "IdentityReport", "overlap"]


def count[R](rows: Iterable[R], where: Callable[[R], bool] | None = None) -> Known[int]:
    """How many rows there are, or how many meet a condition. Each row counts once."""
    return Known(sum(1 for row in rows if where is None or where(row)))


def distinct[R](
    rows: Iterable[R],
    by: Callable[[R], Hashable],
    where: Callable[[R], bool] | None = None,
) -> Known[int]:
    """Count literal keys, including None. Use identities for incomplete records."""
    return Known(len({by(row) for row in rows if where is None or where(row)}))


@dataclass(frozen=True)
class IdentityReport[K: Hashable, R]:
    """Reports grouped by confirmed key, with missing identities counted separately."""

    groups: Mapping[K, tuple[R, ...]]
    unresolved: int
    complete: bool

    def __post_init__(self) -> None:
        if type(self.complete) is not bool:
            raise ValueError("Declare whether the selected reports are complete.")
        if type(self.unresolved) is not int or self.unresolved < 0:
            raise ValueError("Unresolved reports must be a nonnegative count.")
        groups = {key: tuple(rows) for key, rows in self.groups.items()}
        if any(key is None or isinstance(key, Unknown) or not rows for key, rows in groups.items()):
            raise ValueError("Each group needs a confirmed key and at least one report.")
        object.__setattr__(self, "groups", MappingProxyType(groups))

    @property
    def confirmed(self) -> frozenset[K]:
        """The distinct keys actually identified, even with partial coverage."""
        return frozenset(self.groups)

    @property
    def reports(self) -> int:
        """Number of selected rows, including duplicates and unidentified reports."""
        return self.unresolved + sum(len(rows) for rows in self.groups.values())

    def _gap(self) -> Unknown | None:
        if self.unresolved:
            return Unknown("Some reports lack an identity.", "A key for each report.")
        if not self.complete:
            return Unknown("The reports may omit items.", "Complete coverage of the requested scope.")
        return None

    def count(
        self, *, inventory: int | None = None
    ) -> Known[int] | Bounded[int] | Unknown | Inconsistent:
        """Count distinct items in scope. Supply an inventory only for positive reports.

        Each such report concerns one item in a closed inventory of this size.
        Unidentified reports may repeat an item. Incomplete coverage also permits
        items with no reports at all.
        """
        known = len(self.groups)
        if inventory is None:
            gap = self._gap()
            return gap if gap is not None else Known(known)

        if type(inventory) is not int or inventory < 0:
            raise ValueError("Inventory size must be a nonnegative integer.")
        low = max(known, 1 if self.unresolved else 0)
        if low > inventory:
            return Inconsistent((f"Reports require at least {low} items", f"Inventory of {inventory}"))
        high = min(inventory, known + self.unresolved) if self.complete else inventory
        return Known(low) if low == high else Bounded(low, high)

    def values[V: Hashable](
        self, value: Callable[[R], V | None | Unknown]
    ) -> Known[Mapping[K, V]] | Inconsistent | Unknown:
        """Return one agreed value per identity for aggregation across the full scope.

        A conflict within a key is visible even with partial coverage. Missing
        keys, values or coverage prevent a complete result.
        """
        agreed: dict[K, V] = {}
        conflicts: list[str] = []
        missing = False
        for key, rows in self.groups.items():
            observed: dict[V, None] = {}
            for row in rows:
                v = value(row)
                if v is None or isinstance(v, Unknown):
                    missing = True
                else:
                    observed[v] = None
            if len(observed) > 1:
                conflicts.extend(f"{key!r} reports {v!r}" for v in observed)
            elif observed:
                agreed[key] = next(iter(observed))
        if conflicts:
            return Inconsistent(tuple(conflicts))
        gap = self._gap()
        if gap is not None:
            return gap
        if missing:
            return Unknown("Some reports lack a value.", "A value for each report.")
        return Known(MappingProxyType(agreed))


def identities[R, K: Hashable](
    rows: Iterable[R],
    by: Callable[[R], K | None | Unknown],
    *,
    complete: bool,
    missing: Callable[[K], bool] | None = None,
    where: Callable[[R], bool] | None = None,
) -> IdentityReport[K, R]:
    """Group selected rows in one pass. Set complete when every item in scope is reported.

    The caller defines the scope after filtering and supplies the identity key.
    None and Unknown always mean an unresolved key. Use missing for additional
    placeholders, including partially specified composite keys.
    """
    groups: dict[K, list[R]] = {}
    unresolved = 0
    for row in rows:
        if where is not None and not where(row):
            continue
        key = by(row)
        if key is None or isinstance(key, Unknown) or (missing is not None and missing(key)):
            unresolved += 1
        else:
            groups.setdefault(key, []).append(row)
    return IdentityReport({key: tuple(group) for key, group in groups.items()}, unresolved, complete)


def overlap(total: int, *meeting: int) -> Bounded[int]:
    """How many of ``total`` things meet every condition, when only each separate count was kept.

    The separate counts fix a range. Which members overlap was not recorded.
    """
    if any(n < 0 or n > total for n in meeting):
        raise ValueError("A count cannot be negative or exceed the total.")
    low = max(0, sum(meeting) - (len(meeting) - 1) * total)
    return Bounded(low, min(meeting, default=total))

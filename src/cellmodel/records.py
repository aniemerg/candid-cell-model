"""Questions about a supplied record.

A record is a tuple of typed rows: crossings, contacts, entries. A question is
an ordinary typed function over it. Nothing here advances time. The rows were
supplied, and counting them changes nothing.
"""

from __future__ import annotations

from collections.abc import Callable, Hashable, Iterable

from cellmodel.answers import Bounded, Known

__all__ = ["count", "distinct", "overlap"]


def count[R](rows: Iterable[R], where: Callable[[R], bool] | None = None) -> Known[int]:
    """How many rows there are, or how many meet a condition. Each row counts once."""
    return Known(sum(1 for row in rows if where is None or where(row)))


def distinct[R](
    rows: Iterable[R],
    by: Callable[[R], Hashable],
    where: Callable[[R], bool] | None = None,
) -> Known[int]:
    """How many different things the rows are about. Two rows about one thing count once."""
    return Known(len({by(row) for row in rows if where is None or where(row)}))


def overlap(total: int, *meeting: int) -> Bounded[int]:
    """How many of ``total`` things meet every condition, when only each separate count was kept.

    The separate counts fix a range. Which members overlap was not recorded.
    """
    if any(n < 0 or n > total for n in meeting):
        raise ValueError("A count cannot be negative or exceed the total.")
    low = max(0, sum(meeting) - (len(meeting) - 1) * total)
    return Bounded(low, min(meeting, default=total))

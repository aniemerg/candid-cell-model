"""Read signed totals for completed intervals without choosing a history inside them."""

from __future__ import annotations

from dataclasses import dataclass, field

from cellmodel.answers import Inapplicable, Known, LostResolution, Unknown
from cellmodel.components import Stock
from cellmodel.units import Quantity, UnitError, is_time

__all__ = ["IntervalTotal", "TransferRecord"]

type _Reading = Known[Quantity] | Unknown | LostResolution


def _check_window(since: Quantity | None, until: Quantity | None) -> None:
    for time in (since, until):
        if time is not None and (not isinstance(time, Quantity) or not is_time(time.unit)):
            raise UnitError(f"{time} must be a time.")
    if since is not None and until is not None and since >= until:
        raise ValueError("An interval must end after it starts.")


@dataclass(frozen=True)
class IntervalTotal:
    """A signed net amount. Omit both times if only the whole occurrence was recorded."""

    occurrence: str
    amount: Quantity | Unknown
    since: Quantity | None = field(default=None, kw_only=True)
    until: Quantity | None = field(default=None, kw_only=True)

    def __post_init__(self) -> None:
        if not isinstance(self.occurrence, str) or not self.occurrence.strip():
            raise ValueError("Each occurrence needs a name.")
        if not isinstance(self.amount, (Quantity, Unknown)):
            raise TypeError("Supply an amount with a unit or unknown(reason).")
        if (self.since is None) != (self.until is None):
            raise ValueError("Supply both times or omit both.")
        _check_window(self.since, self.until)


def _start(row: IntervalTotal) -> Quantity:
    if row.since is None:
        raise ValueError("Multiple intervals need times to establish coverage.")
    return row.since


@dataclass(frozen=True)
class TransferRecord:
    """Non-overlapping totals for one route. Positive amounts move from source to target.

    Each occurrence names one complete interval on this route. Keep alternative
    histories or different resolutions in separate records. A single untimed
    occurrence can still answer questions about its total and both endpoints.
    """

    source: str
    target: str
    intervals: tuple[IntervalTotal, ...]

    def __post_init__(self) -> None:
        if not all(isinstance(name, str) and name.strip() for name in (self.source, self.target)):
            raise ValueError("Supply endpoint names.")
        if self.source == self.target:
            raise ValueError("Name two distinct endpoints.")
        rows = tuple(self.intervals)
        if len({row.occurrence for row in rows}) != len(rows):
            raise ValueError("An occurrence may appear only once in a transfer record.")
        if len({row.amount.unit for row in rows if isinstance(row.amount, Quantity)}) > 1:
            raise UnitError("Use one amount unit throughout a transfer record.")
        if len(rows) > 1:
            # Comparing quantities also checks that all rows use the same clock.
            rows = tuple(sorted(rows, key=_start))
            for left, right in zip(rows, rows[1:]):
                assert left.until is not None and right.since is not None
                if left.until > right.since:
                    raise ValueError(f"Intervals {left.occurrence} and {right.occurrence} overlap.")
        object.__setattr__(self, "intervals", rows)

    def total(self, *, since: Quantity | None = None, until: Quantity | None = None) -> _Reading:
        """Net amount over complete intervals. Omitted ends default to the record's ends."""
        return self._read(since, until, mean=False)

    def mean_rate(self, *, since: Quantity | None = None, until: Quantity | None = None) -> _Reading:
        """The signed total divided by the duration of the requested window."""
        return self._read(since, until, mean=True)

    def change(
        self, what: str | Stock, *, since: Quantity | None = None, until: Quantity | None = None
    ) -> _Reading | Inapplicable:
        """This route's contribution to the change at one endpoint."""
        key = what.key if isinstance(what, Stock) else what
        if key not in (self.source, self.target):
            return Inapplicable(f"{key} is not an endpoint of this transfer.")
        result = self.total(since=since, until=until)
        if not isinstance(result, Known):
            return result
        if isinstance(what, Stock) and what.unit != result.value.unit:
            raise UnitError(f"{key} uses {what.unit}, the record uses {result.value.unit}.")
        return Known(-result.value) if key == self.source else result

    def _read(self, since: Quantity | None, until: Quantity | None, *, mean: bool) -> _Reading:
        _check_window(since, until)
        if not self.intervals:
            return Unknown("No intervals were supplied.", "A completed transfer.")
        first, last = self.intervals[0], self.intervals[-1]
        if first.since is None:
            if mean or since is not None or until is not None:
                return Unknown(f"{first.occurrence} has no times.", "The start and end times.")
            return first.amount if isinstance(first.amount, Unknown) else Known(first.amount)

        start = first.since if since is None else since
        end = last.until if until is None else until
        assert end is not None
        if start.unit != first.since.unit or end.unit != first.since.unit:
            raise UnitError(f"Query times must be in {first.since.unit}.")
        _check_window(start, end)
        wanted = f"The net transfer {self.source} → {self.target} from {start} to {end}."
        gap = Unknown("The record does not cover the requested interval.", wanted)
        cursor = start
        total: Quantity | None = None
        partial: list[str] = []
        for row in self.intervals:
            assert row.since is not None and row.until is not None
            if row.until <= start or row.since >= end:
                continue
            if row.since > cursor:
                return gap
            if isinstance(row.amount, Unknown):
                return row.amount
            if row.since < start or row.until > end:
                partial.append(f"{row.occurrence} ({row.since} to {row.until})")
            cursor = row.until
            total = row.amount if total is None else total + row.amount
        if cursor < end or total is None:
            return gap
        if partial:
            kept = f"whole intervals for {self.source} → {self.target} including " + " and ".join(partial)
            return LostResolution(kept, wanted)
        return Known(total / (end - start) if mean else total)

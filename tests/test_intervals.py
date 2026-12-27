"""What follows from completed transfers when no rate history was supplied."""

from fractions import Fraction

import pytest

from cellmodel import (
    Inapplicable,
    IntervalTotal,
    Known,
    LostResolution,
    Stock,
    T,
    TransferRecord,
    U,
    UnitError,
    Unknown,
    amol,
    s,
    time_unit,
    unknown,
)


def test_equal_whole_means_allow_different_second_windows() -> None:
    ms = time_unit("ms")

    def split(first: float, second: float) -> TransferRecord:
        return TransferRecord("A", "B", (
            IntervalTotal("early", first * amol, since=0 * ms, until=1 * ms),
            IntervalTotal("late", second * amol, since=1 * ms, until=2 * ms),
        ))

    early = split(0.020, 0)
    even = split(0.010, 0.010)
    whole = TransferRecord("A", "B", (
        IntervalTotal("both", 0.020 * amol, since=0 * ms, until=2 * ms),
    ))
    for record in (early, even, whole):
        assert record.total() == Known(0.020 * amol)
        assert record.mean_rate() == Known(0.010 * amol / ms)
        assert record.change("A") == Known(-0.020 * amol)
        assert record.change("B") == Known(0.020 * amol)
    assert early.mean_rate(since=1 * ms) == Known(0 * amol / ms)
    assert even.mean_rate(since=1 * ms) == Known(0.010 * amol / ms)
    lost = whole.mean_rate(since=1 * ms)
    assert isinstance(lost, LostResolution)
    assert "both" in lost.kept and "1 ms" in lost.needs
    # A net zero can still contain equal amounts in opposite directions.
    assert isinstance(early.change("B", since=1.5 * ms), LostResolution)


@pytest.mark.parametrize("n", [0.1, 0, -0.1])
def test_untimed_transfer_has_a_sign_and_no_mean(n: float) -> None:
    record = TransferRecord("P", "Q", (IntervalTotal("receipt", n * amol),))
    for _ in range(2):
        assert record.total() == Known(n * amol)
        assert record.change("P") == Known(-n * amol)
        assert record.change("Q") == Known(n * amol)
    assert isinstance(record.mean_rate(), Unknown)
    assert isinstance(record.total(since=0 * s, until=1 * s), Unknown)
    assert isinstance(record.change("R"), Inapplicable)


def test_two_routes_contribute_separately_to_the_same_endpoint() -> None:
    incoming = TransferRecord("A", "B", (
        IntervalTotal("delivery", 2 * U, since=0 * T, until=2 * T),
        IntervalTotal("rest", 0 * U, since=2 * T, until=4 * T),
    ))
    outgoing = TransferRecord("B", "C", (
        IntervalTotal("first", 1 * U, since=0 * T, until=2 * T),
        IntervalTotal("second", 2 * U, since=2 * T, until=4 * T),
    ))
    assert incoming.change("B", until=2 * T) == Known(2 * U)
    assert outgoing.change("B", until=2 * T) == Known(-1 * U)
    assert incoming.change("B") == Known(2 * U)
    assert outgoing.change("B") == Known(-3 * U)
    assert outgoing.change("C") == Known(3 * U)
    assert isinstance(incoming.change("C"), Inapplicable)
    assert isinstance(outgoing.change("B", until=3 * T), LostResolution)


def test_mean_uses_elapsed_time_across_unequal_unsorted_windows() -> None:
    short = IntervalTotal("short", 3 * U, since=0 * T, until=1 * T)
    long = IntervalTotal("long", -1 * U, since=1 * T, until=4 * T)
    record = TransferRecord("A", "B", (long, short))
    assert record.intervals == (short, long)
    assert record.total() == Known(2 * U)
    assert record.mean_rate() == Known(Fraction(1, 2) * U / T)
    assert record.mean_rate(since=1 * T) == Known(Fraction(-1, 3) * U / T)
    assert record.change("A", since=1 * T) == Known(1 * U)
    assert record.total(until=1 * T) == Known(3 * U)
    assert isinstance(record.total(since=1 * T, until=3 * T), LostResolution)
    cut = record.total(since=0.5 * T, until=3 * T)
    assert isinstance(cut, LostResolution)
    assert "short" in cut.kept and "long" in cut.kept and "A → B" in cut.needs


def test_change_checks_the_stock_unit_when_given_a_stock() -> None:
    record = TransferRecord("A", "B", (IntervalTotal("receipt", 1 * U),))
    assert record.change(Stock("A", U)) == Known(-1 * U)
    assert record.change(Stock("B", U)) == Known(1 * U)
    with pytest.raises(UnitError):
        record.change(Stock("A", amol))


def test_a_missing_amount_affects_only_queries_that_need_it() -> None:
    missing = unknown("Lost receipt", needs="Second amount")
    record = TransferRecord("A", "B", (
        IntervalTotal("first", 2 * U, since=0 * T, until=2 * T),
        IntervalTotal("second", missing, since=2 * T, until=4 * T),
    ))
    assert record.total(until=2 * T) == Known(2 * U)
    assert record.change("A") == missing
    assert record.mean_rate(since=2 * T) == missing
    assert record.total(since=3 * T) == missing
    assert TransferRecord("A", "B", (IntervalTotal("one", missing),)).total() == missing


def test_gaps_and_unobserved_ends_are_unknown_even_with_partial_neighbors() -> None:
    record = TransferRecord("A", "B", (
        IntervalTotal("first", 2 * U, since=1 * T, until=3 * T),
        IntervalTotal("last", 5 * U, since=4 * T, until=6 * T),
    ))
    assert isinstance(record.total(), Unknown)
    assert isinstance(record.total(since=2 * T, until=5 * T), Unknown)
    assert isinstance(record.total(since=3 * T, until=4 * T), Unknown)
    assert isinstance(record.total(since=0 * T, until=3 * T), Unknown)
    assert isinstance(record.mean_rate(since=4 * T, until=7 * T), Unknown)
    assert record.total(since=4 * T) == Known(5 * U)
    assert isinstance(TransferRecord("A", "B", ()).total(), Unknown)


def test_reject_ambiguous_identity_or_coverage() -> None:
    first = IntervalTotal("first", 1 * U, since=0 * T, until=2 * T)
    with pytest.raises(ValueError, match="occurrence"):
        TransferRecord("A", "B", (first, first))
    with pytest.raises(ValueError, match="occurrence"):
        TransferRecord("A", "B", (first, IntervalTotal("first", 2 * U, since=2 * T, until=3 * T)))
    with pytest.raises(ValueError, match="overlap"):
        TransferRecord("A", "B", (first, IntervalTotal("combined", 2 * U, since=0 * T, until=3 * T)))
    with pytest.raises(ValueError, match="times"):
        TransferRecord("A", "B", (first, IntervalTotal("other", 2 * U)))
    with pytest.raises(ValueError, match="endpoints"):
        TransferRecord("A", "A", (first,))
    with pytest.raises(ValueError, match="name"):
        IntervalTotal(" ", 0 * U)


def test_units_and_times_are_checked_at_entry_and_at_query() -> None:
    first = IntervalTotal("first", 3 * U, since=0 * s, until=2 * s)
    record = TransferRecord("A", "B", (first,))
    with pytest.raises(UnitError):
        IntervalTotal("wrong", 1 * U, since=0 * U, until=1 * U)
    with pytest.raises(UnitError):
        IntervalTotal("wrong", 1 * U, since=0 * T, until=1 * s)
    with pytest.raises(UnitError):
        TransferRecord("A", "B", (first, IntervalTotal("next", 1 * U, since=2 * T, until=3 * T)))
    with pytest.raises(UnitError):
        TransferRecord("A", "B", (first, IntervalTotal("next", 1 * amol, since=2 * s, until=3 * s)))
    with pytest.raises(UnitError):
        record.total(since=0 * T, until=2 * T)
    with pytest.raises(UnitError):
        record.change("B", until=1 * U)
    with pytest.raises(ValueError, match="both"):
        IntervalTotal("incomplete", 1 * U, since=0 * s)
    for end in (0, -1):
        with pytest.raises(ValueError, match="after"):
            IntervalTotal("invalid", 1 * U, since=0 * s, until=end * s)
        with pytest.raises(ValueError, match="after"):
            record.mean_rate(since=0 * s, until=end * s)

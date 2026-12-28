"""Identity and coverage regressions from the independent record reviews."""

from itertools import combinations, product
from typing import NamedTuple

import pytest

from cellmodel import (
    Bounded,
    IdentityReport,
    Inconsistent,
    Known,
    Unknown,
    distinct,
    identities,
    unknown,
)


class Report(NamedTuple):
    source: str
    key: str | None
    units: int | None


def test_781_two_reports_can_have_one_two_or_unresolved_identities() -> None:
    same = identities(("a", "a"), by=lambda k: k, complete=True)
    split = identities(("a", "b"), by=lambda k: k, complete=True)
    hidden = identities(("a", None), by=lambda k: k, complete=True)
    removed = identities(("a",), by=lambda k: k, complete=True)

    assert same.reports == split.reports == hidden.reports == 2
    assert removed.reports == 1
    assert same.confirmed == hidden.confirmed == removed.confirmed == {"a"}
    assert same.count() == removed.count() == Known(1)
    assert split.confirmed == {"a", "b"}
    assert split.count() == Known(2)
    assert hidden.unresolved == 1
    result = hidden.count()
    assert isinstance(result, Unknown)
    assert result.reason and result.needs
    # Literal key counting remains available, including None as an ordinary key.
    assert distinct(("a", None), by=lambda k: k) == Known(2)


def test_787_positive_reports_about_a_two_item_inventory() -> None:
    def positives(*keys: int | None) -> Known[int] | Bounded[int] | Unknown | Inconsistent:
        return identities(keys, by=lambda k: k, complete=False).count(inventory=2)

    assert positives() == Bounded(0, 2)
    assert positives(None) == positives(None, None) == Bounded(1, 2)
    assert positives(1, 1) == positives(1, None) == Bounded(1, 2)
    assert positives(1, 2) == Known(2)
    complete = identities((1, None, 1), by=lambda k: k, complete=True)
    assert complete.count(inventory=4) == Bounded(1, 2)
    assert complete.count(inventory=1) == Known(1)


def test_871_coverage_changes_what_unreported_items_can_mean() -> None:
    full = identities((1, 2, 3), by=lambda k: k, complete=True)
    partial = identities((1, 2, 3), by=lambda k: k, complete=False)
    assert full.complete and not partial.complete
    assert full.confirmed == partial.confirmed == {1, 2, 3}
    assert full.count(inventory=4) == Known(3)
    assert partial.count(inventory=4) == Bounded(3, 4)
    result = partial.count()
    assert isinstance(result, Unknown)
    assert result.reason and result.needs


def test_943_matching_endpoints_cannot_replace_a_missing_key() -> None:
    def classify(second: str | None) -> IdentityReport[str, Report]:
        rows = (Report("a", "e", 1), Report("b", second, 1), Report("summary", None, None))
        return identities(
            iter(rows), by=lambda r: r.key, where=lambda r: r.source != "summary", complete=True
        )

    shared, hidden = classify("e"), classify(None)
    assert shared.reports == hidden.reports == 2
    assert shared.confirmed == hidden.confirmed == {"e"}
    assert shared.count() == Known(1)
    assert shared.values(lambda r: r.units) == Known({"e": 1})
    assert hidden.unresolved == 1
    assert isinstance(hidden.count(), Unknown)
    assert isinstance(hidden.values(lambda r: r.units), Unknown)


def test_1421_shared_key_requires_agreement_before_aggregation() -> None:
    a = Report("a", "e", 1)
    b = Report("b", "e", 1)
    zero = Report("b", "e", 0)
    agreed = identities((a, b), by=lambda r: r.key, complete=True)
    assert agreed.reports == 2
    assert agreed.values(lambda r: r.units) == Known({"e": 1})
    assert identities((zero,), by=lambda r: r.key, complete=True).values(
        lambda r: r.units
    ) == Known({"e": 0})
    for rows in ((a, zero), (zero, a)):
        conflict = identities(rows, by=lambda r: r.key, complete=True)
        assert conflict.count() == Known(1)
        assert conflict.groups["e"] == rows
        result = conflict.values(lambda r: r.units)
        assert isinstance(result, Inconsistent)
        assert any("'e'" in declaration for declaration in result.declarations)


def test_complete_empty_and_missing_records_are_distinct() -> None:
    rows: list[Report] = []
    full = identities(rows, by=lambda r: r.key, complete=True)
    partial = identities(rows, by=lambda r: r.key, complete=False)
    assert full.count() == Known(0)
    assert full.values(lambda r: r.units) == Known({})
    assert isinstance(partial.count(), Unknown)
    assert isinstance(partial.values(lambda r: r.units), Unknown)
    assert partial.count(inventory=0) == Known(0)
    assert full.reports == partial.reports == full.unresolved == partial.unresolved == 0


def test_custom_blanks_are_unresolved_individually_and_zero_is_a_valid_key() -> None:
    def placeholder(key: int) -> bool:
        return key == -1

    rows = (0, 0, -1, -1, None, unknown("missing label"))
    found = identities(rows, by=lambda k: k, missing=placeholder, complete=True)
    assert found.confirmed == {0}
    assert found.reports == 6 and found.unresolved == 4
    assert found.count(inventory=10) == Bounded(1, 5)


def test_composite_keys_and_source_specific_blanks() -> None:
    rows = (("a", "x"), ("b", "x"), ("a", ""), ("a", ""))
    found = identities(rows, by=lambda r: r, complete=True, missing=lambda pair: "" in pair)
    assert found.confirmed == {("a", "x"), ("b", "x")}
    assert found.unresolved == 2
    assert isinstance(found.values(lambda r: r[0]), Unknown)


def test_report_keeps_its_own_index_and_rejects_invalid_groups() -> None:
    groups = {"a": (1, 1)}
    report = IdentityReport(groups, unresolved=0, complete=True)
    groups.clear()
    assert report.confirmed == {"a"} and report.reports == 2
    with pytest.raises(ValueError):
        IdentityReport({"a": (1,)}, unresolved=-1, complete=True)
    with pytest.raises(ValueError):
        IdentityReport({"a": ()}, unresolved=0, complete=True)
    with pytest.raises(ValueError):
        IdentityReport({None: (1,)}, unresolved=0, complete=True)


def test_an_impossible_inventory_differs_from_an_invalid_size() -> None:
    found = identities(("a", "b"), by=lambda k: k, complete=False)
    assert isinstance(found.count(inventory=1), Inconsistent)
    anonymous: IdentityReport[int, None] = identities((None,), by=lambda k: k, complete=True)
    assert isinstance(anonymous.count(inventory=0), Inconsistent)
    with pytest.raises(ValueError):
        found.count(inventory=-1)
    with pytest.raises(ValueError):
        found.count(inventory=True)


def test_agreed_values_count_each_key_once_even_when_amounts_match() -> None:
    rows = (Report("a", "x", 1), Report("b", "x", 1), Report("a", "y", 2), Report("c", "z", 1))
    agreed = identities(rows, by=lambda r: r.key, complete=True).values(lambda r: r.units)
    assert isinstance(agreed, Known)
    assert agreed.value == {"x": 1, "y": 2, "z": 1}
    assert sum(agreed.value.values()) == 4


def test_missing_values_and_coverage_do_not_hide_a_conflict() -> None:
    rows = (Report("a", "x", None), Report("b", "x", 1))
    found = identities(rows, by=lambda r: r.key, complete=True)
    assert found.count() == Known(1)
    missing = found.values(lambda r: r.units)
    assert isinstance(missing, Unknown) and missing.reason and missing.needs
    result = found.values(lambda r: r.units if r.units is not None else unknown("unreported"))
    assert isinstance(result, Unknown)
    partial = identities(
        rows + (Report("c", "x", 0), Report("d", None, 2)), by=lambda r: r.key, complete=False
    )
    result = partial.values(lambda r: r.units)
    assert isinstance(result, Inconsistent)
    assert set(result.declarations) == {"'x' reports 0", "'x' reports 1"}


def test_bounds_match_every_completion_of_small_inventories() -> None:
    for size in range(4):
        inventory = range(size)
        subsets = [s for n in range(size + 1) for s in combinations(inventory, n)]
        for named, blanks, complete in product(subsets, range(4), (True, False)):
            labels: tuple[int | None, ...] = named + (None,) * blanks
            result = identities(labels, by=lambda k: k, complete=complete).count(inventory=size)
            # Each blank can alias any item. Partial coverage allows additional unseen items.
            possible = {
                len(set(named + resolved + extra))
                for resolved in product(inventory, repeat=blanks)
                for extra in ([()] if complete else subsets)
            }
            if not possible:
                assert isinstance(result, Inconsistent)
            elif len(possible) == 1:
                assert result == Known(next(iter(possible)))
            else:
                assert isinstance(result, Bounded)
                assert set(range(result.low, result.high + 1)) == possible

"""Integration checks for the single SC01 inventory and its explicit assumptions."""

import pytest

from cellmodel import Approximate, Known, Quantity, Severity, T, U, Unknown, compose, unknown
from runs import shared_cell as sc


def test_the_two_source_readings_share_one_inventory() -> None:
    # Inspect declarations before indexing by key, which could hide a repeated key.
    facts = [fact for part in sc.model.contributions for fact in part.facts]
    assert len(facts) == len({f.key for f in facts}) == 9
    assert {f.owner for f in facts} == {sc.cell.name}
    assert set(sc.both.start) == {f.key for f in facts}
    assert sc.model.claimants(sc.free1.key) == (sc.assembly1.assemble.key,)
    assert set(sc.model.changed_by(sc.marked.key)) == {
        sc.mark1.methylate.key, sc.mark2.methylate.key
    }
    assert not sc.both.check()


def test_removing_sharing_rules_exposes_both_unresolved_choices() -> None:
    without = compose(sc.cell, sc.assembly1, sc.assembly2, sc.mark1, sc.mark2)
    issues = without.check()
    assert len(issues) == 2
    assert all(d.code == "unshared-stock" and d.severity == Severity.OPEN for d in issues)
    assert {d.where[0] for d in issues} == {sc.shared.key, sc.unmarked.key}


def test_a_tight_common_budget_is_shared_in_proportion_to_unequal_requests() -> None:
    plan = sc.both.changing({sc.free2: 0.5 * U}, label="Unequal demand")
    result = plan.with_parameters({sc.partners.ceiling: 0.75 / T}, label="Tight budget").execute()
    assert result.status == "settled"
    # Initial requests 1 and 0.5 U/T together exceed the available 0.75 U/T.
    for instance, expected in ((sc.assembly1, 0.5), (sc.assembly2, 0.25)):
        rate = result.rate(instance.assemble, at=0 * T)
        assert isinstance(rate, (Known, Approximate)) and isinstance(rate.value, Quantity)
        assert rate.value.unit == U / T
        assert float(rate.value.value) == pytest.approx(expected)


def test_unknown_other_supply_cannot_be_treated_as_absence() -> None:
    missing = sc.both.changing(
        {sc.free2: unknown("unreported", needs="initial EZH2")}, label="Unknown supply"
    ).execute()
    assert missing.status == "open"
    for stock in (sc.bound1, sc.bound2, sc.marked):
        answer = missing.value(stock)
        assert isinstance(answer, Unknown)
        assert sc.free2.key in answer.reason
    assert sc.first_only.execute().status == "settled"

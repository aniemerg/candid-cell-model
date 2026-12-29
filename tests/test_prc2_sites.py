"""SC01 checks on the common inventory. All values are synthetic."""

from math import exp

import pytest

from cellmodel import Approximate, Known, Quantity, T, U
from runs import shared_cell as sc


def amount(answer: object) -> float:
    assert isinstance(answer, (Known, Approximate))
    assert isinstance(answer.value, Quantity) and answer.value.unit == U
    return float(answer.value.value)


def test_second_writer_changes_the_same_marked_stock() -> None:
    inactive = sc.both.with_parameters(
        {sc.mark2.activity: 0 / (U * T)}, label="Only the second writer is inactive"
    )
    assert set(sc.both.difference(inactive)) == {sc.mark2.activity.key}
    both, one = sc.both.execute(), inactive.execute()
    assert both.status == one.status == "settled"
    for at in (1 * T, 4 * T):
        assert amount(one.value(sc.bound2, at)) > 0
        assert amount(one.value(sc.bound2, at)) == pytest.approx(amount(both.value(sc.bound2, at)))
        assert amount(one.value(sc.mark2.methylate.total, at)) == 0
        assert 0 < amount(one.value(sc.marked, at)) < amount(both.value(sc.marked, at))
        # With less competition for sites, the first writer marks more on its own.
        assert amount(one.value(sc.mark1.methylate.total, at)) > amount(
            both.value(sc.mark1.methylate.total, at)
        )


def test_two_requests_share_one_tight_site_budget() -> None:
    # Fix equal assembled amounts and request a synthetic 2:1 split. Combined
    # demand is 0.75 per T, so the 0.25 per T ceiling binds throughout.
    loaded = sc.both.changing(
        {
            sc.free1: 0.5 * U, sc.free2: 0.5 * U, sc.shared: 0 * U,
            sc.specific1: 0.5 * U, sc.specific2: 0.5 * U,
            sc.bound1: 0.5 * U, sc.bound2: 0.5 * U,
        },
        label="All shared material starts bound",
    )
    result = loaded.with_parameters(
        {
            sc.assembly1.dissociation: 0 / T, sc.assembly2.dissociation: 0 / T,
            sc.mark1.activity: 1 / (U * T), sc.mark2.activity: 0.5 / (U * T),
            sc.sites.ceiling: 0.25 / T,
        },
        label="Limited site access",
    ).execute()
    assert result.status == "settled"
    for t in (1, 2, 4):
        at = t * T
        remaining = amount(result.value(sc.unmarked, at))
        marked = amount(result.value(sc.marked, at))
        first = amount(result.value(sc.mark1.methylate.total, at))
        second = amount(result.value(sc.mark2.methylate.total, at))
        assert remaining == pytest.approx(4 * exp(-0.25 * t))
        assert remaining + marked == pytest.approx(4)
        assert first + second == pytest.approx(marked)
        assert first == pytest.approx(2 * second)

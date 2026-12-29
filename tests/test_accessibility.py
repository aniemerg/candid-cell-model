"""Synthetic SC02 comparisons through the shared entry point."""

import pytest

from cellmodel import Approximate, Known, Quantity, Record, Result, Run, Stock, T, U
from runs import accessibility as ac
from runs import shared_cell as sc


def execute(plan: Run) -> Result:
    result = plan.execute()
    assert result.status == "settled", (plan.label, result.status)
    return result


@pytest.fixture(scope="module")
def reference() -> Result:
    return execute(sc.expanded)


def amount(result: Result, key: Stock | Record, t: int = 4) -> float:
    answer = result.value(key, at=t * T)
    assert isinstance(answer, (Known, Approximate)), (key.key, t, answer)
    assert isinstance(answer.value, Quantity) and answer.value.unit == U
    assert answer.value.value >= 0
    return float(answer.value.value)


def test_opening_allows_entry(reference: Result) -> None:
    off = execute(sc.expanded.with_parameters({ac.opening.activity: 0 / (U * T)}, label="No GBAF"))
    for item in (ac.opened, ac.pausing.pause.total, ac.productive):
        assert amount(reference, item) > amount(off, item) == 0


def test_compaction_limits_pol_ii_use(reference: Result) -> None:
    off = execute(sc.expanded.with_parameters(
        {ac.compaction.activity: 0 / (U * T)}, label="No PRC1 compaction",
    ))
    assert amount(reference, ac.compaction.compact.total) > 0
    for item in (ac.opened, ac.pausing.pause.total, ac.elongation.release.total):
        assert amount(off, item) > amount(reference, item) > 0


def test_access_gates_entry_to_pause(reference: Result) -> None:
    off = execute(sc.expanded.with_parameters({ac.pausing.loading: 0 / T}, label="No loading"))
    assert amount(off, ac.opened) == pytest.approx(amount(reference, ac.opened))
    assert amount(off, ac.free) == pytest.approx(1)
    assert amount(off, ac.elongation.release.total) == 0 < amount(reference, ac.productive)
    assert ac.recruitable(1 * U, 1 * U, 3 * U) == 0.25 * U
    assert ac.recruitable(1 * U, 0 * U, 0 * U) == 0 * U


def test_recycling_resupplies_free_pol_ii(reference: Result) -> None:
    off = execute(sc.expanded.with_parameters({ac.elongation.turnover: 0 / T}, label="No recycling"))
    assert amount(off, ac.free) < amount(reference, ac.free)
    assert amount(off, ac.pausing.pause.total) < amount(reference, ac.pausing.pause.total)


def test_access_and_pol_ii_balances(reference: Result) -> None:
    for t in range(5):
        opened = amount(reference, ac.opened, t)
        made = amount(reference, ac.opening.remodel.total, t)
        lost = amount(reference, ac.compaction.compact.total, t)
        assert opened == pytest.approx(made - lost)
        assert opened + amount(reference, ac.closed, t) == pytest.approx(4)
        load = amount(reference, ac.pausing.pause.total, t)
        release = amount(reference, ac.elongation.release.total, t)
        recycle = amount(reference, ac.elongation.recycle.total, t)
        assert amount(reference, ac.free, t) == pytest.approx(1 - load + recycle)
        assert amount(reference, ac.paused, t) == pytest.approx(load - release)
        assert amount(reference, ac.productive, t) == pytest.approx(release - recycle)


def test_brd4_opening_and_release_are_separable(reference: Result) -> None:
    no_aid = execute(sc.expanded.with_parameters({ac.opening.aid: 0 / U}, label="Unaided GBAF"))
    basal = execute(sc.expanded.with_parameters(
        {ac.elongation.enhancement: 0 / (U * T)}, label="Basal release",
    ))
    assert amount(no_aid, ac.opened) < amount(reference, ac.opened)
    assert amount(basal, ac.opened) == pytest.approx(amount(reference, ac.opened))
    assert amount(basal, ac.paused) > amount(reference, ac.paused)
    assert amount(basal, ac.elongation.recycle.total) < amount(reference, ac.elongation.recycle.total)

import pytest

from cellmodel import Approximate, Known, Quantity, Result, Stock, T, U
from runs import acetylation as ac, shared_cell as sc
from runs.contributions.l07_nua4 import association, nua4_available, nua4_local


def amount(result: Result, stock: Stock) -> float:
    value = result.value(stock)
    assert isinstance(value, (Known, Approximate)) and isinstance(value.value, Quantity)
    return float(value.value.value)


def test_nua4_signal_tracks_reader_without_spending_h3_or_reader() -> None:
    baseline = sc.expanded.execute()
    without_reader = sc.expanded.changing({ac.yeats4_free: 0 * U}, label="No YEATS4").execute()
    uncoupled = sc.expanded.with_parameters(
        {association.enrichment: 0 / (U * T)}, label="No local enrichment"
    ).execute()
    for result in (baseline, without_reader, uncoupled):
        assert result.status == "settled"
        assert amount(result, nua4_available) + amount(result, nua4_local) == pytest.approx(1)
        sites = (sc.unmarked, sc.marked, sc.acetylated)
        assert sum(amount(result, s) for s in sites) == pytest.approx(4)
    assert amount(baseline, nua4_local) > 0
    assert amount(without_reader, nua4_local) == amount(uncoupled, nua4_local) == 0
    for stock in (sc.acetylated, ac.yeats4_bound, ac.yeats4_free):
        assert amount(baseline, stock) == pytest.approx(amount(uncoupled, stock), abs=1e-5)

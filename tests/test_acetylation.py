"""Synthetic controls for competing H3K27 modifications and recruitment."""

import pytest

from cellmodel import Result, Stock, T, U
from runs import acetylation as ac
from runs import shared_cell as sc
from runs.nuclear_inventory import acetylated, brd4_bound, marked, unmarked
from tests.test_shared_cell import amount, settled


@pytest.fixture(scope="module")
def baseline() -> Result:
    return settled(sc.expanded)


def test_crebbp_diverts_sites_from_both_prc2_writers(baseline: Result) -> None:
    off = settled(sc.expanded.with_parameters(
        {ac.write.activity: 0 / (U * T)}, label="CREBBP inactive",
    ))
    for stock in (acetylated, brd4_bound, ac.yeats4_bound):
        assert amount(off, stock, 4) == 0 < amount(baseline, stock, 4)
    for writer in (sc.mark1, sc.mark2):
        total = writer.methylate.total
        assert 0 < amount(baseline, total, 4) < amount(off, total, 4)


def test_nurd_returns_sites_for_methylation(baseline: Result) -> None:
    off = settled(sc.expanded.with_parameters(
        {ac.erase.activity: 0 / (U * T)}, label="No NuRD deacetylation",
    ))
    assert amount(baseline, acetylated, 4) < amount(off, acetylated, 4)
    assert amount(baseline, marked, 4) > amount(off, marked, 4)
    for result in (baseline, off):
        for t in (0, 0.5, 1, 2, 4):
            made = amount(result, ac.write.acetylate.total, t)
            lost = amount(result, ac.erase.deacetylate.total, t)
            assert amount(result, acetylated, t) == pytest.approx(made - lost, abs=1e-8)
            sites = sum(amount(result, s, t) for s in (unmarked, marked, acetylated))
            assert sites == pytest.approx(4, abs=1e-8)


@pytest.mark.parametrize("reader,free,bound,other", [
    (ac.brd4, ac.brd4_free, brd4_bound, ac.yeats4_bound),
    (ac.yeats4, ac.yeats4_free, ac.yeats4_bound, brd4_bound),
])
def test_reader_competes_for_docks_without_spending_marks(
    baseline: Result, reader: ac.ReaderRecruitment, free: Stock, bound: Stock, other: Stock,
) -> None:
    off = settled(sc.expanded.changing({free: 0 * U}, label="One reader absent"))
    assert amount(off, bound, 4) == 0
    assert amount(baseline, other, 4) < amount(off, other, 4)
    assert amount(baseline, acetylated, 4) == pytest.approx(amount(off, acetylated, 4))
    assert amount(baseline, reader.release.extent, 4) > 0
    for t in (0, 0.5, 1, 2, 4):
        recruited = amount(baseline, bound, t)
        arrivals = amount(baseline, reader.recruit.extent, t)
        departures = amount(baseline, reader.release.extent, t)
        assert recruited == pytest.approx(arrivals - departures, abs=1e-8)
        assert recruited + amount(baseline, free, t) == pytest.approx(1)
        occupied = recruited + amount(baseline, other, t)
        assert occupied + amount(baseline, ac.free_ac_docks, t) == pytest.approx(1)

"""Controlled comparisons in the shared SC02 run, in synthetic U and T."""

import pytest

from cellmodel import Result, Run, T, U
from runs import methylation as m, shared_cell as sc
from runs.nuclear_inventory import acetylated, h2a, h2aub, marked, unmarked
from tests.test_shared_cell import amount, settled


@pytest.fixture(scope="module")
def stopped() -> Run:
    return sc.stop_writing()


@pytest.fixture(scope="module")
def persistence(stopped: Run) -> tuple[Result, Result]:
    retained = stopped.with_parameters({m.eraser.activity: 0 / T}, label="No erasure")
    assert set(stopped.difference(retained)) == {m.eraser.activity.key}
    return settled(stopped), settled(retained)


def test_loss_after_both_writers_stop(persistence: tuple[Result, Result]) -> None:
    loss, retained = persistence
    prior = settled(sc.expanded)
    initial = amount(prior, marked, 4)
    assert 0 < amount(loss, marked, 4) < initial
    assert amount(retained, marked, 4) == pytest.approx(initial)
    for result in persistence:
        for stock in (marked, unmarked, acetylated, m.cdyl2_bound, h2aub):
            assert amount(result, stock, 0) == pytest.approx(amount(prior, stock, 4))
        for writer in (sc.mark1, sc.mark2):
            assert amount(result, writer.methylate.total, 4) == 0
        for t in (0, 1, 2, 4):
            sites = sum(amount(result, stock, t) for stock in (marked, unmarked, acetylated))
            assert sites == pytest.approx(4)
            erased = amount(result, m.eraser.erase.total, t)
            assert amount(result, marked, t) + erased == pytest.approx(initial)


def test_reader_follows_loss(persistence: tuple[Result, Result]) -> None:
    loss, retained = persistence
    assert 0 < amount(loss, m.cdyl2_bound, 4) < amount(retained, m.cdyl2_bound, 4)
    for result in persistence:
        recruited = amount(result, m.reader.recruit.total, 4)
        released = amount(result, m.reader.release.total, 4)
        assert min(recruited, released) > 0
        bound = amount(result, m.cdyl2_bound, 4)
        assert bound == pytest.approx(amount(result, m.cdyl2_bound, 0) + recruited - released)
        assert bound + amount(result, m.cdyl2_free, 4) == pytest.approx(1)


def test_methyl_sensitive_prc1_retains_basal_activity(
    stopped: Run, persistence: tuple[Result, Result],
) -> None:
    loss, retained = persistence
    basal = settled(stopped.with_parameters({m.prc1.sensitivity: 0 / (U * T)}, label="Basal"))
    assert amount(basal, m.prc1.monoubiquitinate.total, 4) > 0
    assert amount(basal, h2aub, 4) < amount(loss, h2aub, 4) < amount(retained, h2aub, 4)
    assert amount(basal, marked, 4) == pytest.approx(amount(loss, marked, 4))


def test_prdub_recycles_sites_for_prc1(stopped: Run, persistence: tuple[Result, Result]) -> None:
    recycling, _ = persistence
    blocked = settled(stopped.with_parameters({m.prdub.activity: 0 / T}, label="No PR-DUB"))
    written = m.prc1.monoubiquitinate.total
    assert amount(recycling, h2aub, 4) < amount(blocked, h2aub, 4)
    assert amount(recycling, written, 4) > amount(blocked, written, 4)
    for result in (recycling, blocked):
        for t in (0, 1, 2, 4):
            modified = amount(result, h2aub, t)
            assert modified + amount(result, h2a, t) == pytest.approx(4)
            change = amount(result, written, t) - amount(result, m.prdub.remove.total, t)
            assert modified == pytest.approx(amount(result, h2aub, 0) + change)

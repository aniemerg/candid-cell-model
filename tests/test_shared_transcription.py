"""Check the illustrative RNA cohorts upstream of any cytosolic demand."""

import pytest

from cellmodel import Result, T, U
from runs import accessibility as ac
from runs import shared_cell as sc
from runs.contributions.transcription import Transcript, actb, aldh2, allocated
from tests.test_shared_cell import amount, settled


@pytest.fixture(scope="module")
def reference() -> Result:
    return settled(sc.expanded)


def test_completion_weights_include_background() -> None:
    # Even two very large locus weights cannot each claim the full pool.
    for a, b in ((0, 0), (1, 0), (2, 1), (100, 100)):
        first = allocated(1 * U, a * U, b * U)
        second = allocated(1 * U, b * U, a * U)
        assert first + second + (1 * U) / (1 + a + b) == 1 * U


def test_one_budget_and_two_nuclear_balances(reference: Result) -> None:
    for t in (1, 2, 4):
        assigned = 0.0
        for gene, capacity in ((actb, 2), (aldh2, 1)):
            weight = amount(reference, gene.available, t)
            assert weight + amount(reference, gene.unavailable, t) == pytest.approx(capacity)
            made = amount(reference, gene.transcribe.total, t)
            processed = amount(reference, gene.process.total, t)
            exported = amount(reference, gene.export.total, t)
            assert amount(reference, gene.precursor, t) == pytest.approx(made - processed)
            assert amount(reference, gene.mature, t) == pytest.approx(processed - exported)
            assigned += made
        assert 0 < assigned < amount(reference, ac.elongation.recycle.total, t)
    assert amount(reference, actb.export.total, 4) > amount(reference, aldh2.export.total, 4) > 0


@pytest.mark.parametrize("disabled,other", [(actb, aldh2), (aldh2, actb)])
def test_switch_redistributes_completions(
    reference: Result, disabled: Transcript, other: Transcript,
) -> None:
    off = settled(sc.expanded.with_parameters({disabled.activation: 0 / (U * T)}, label="One shut"))
    for key in (disabled.available, disabled.transcribe.total, disabled.export.total):
        assert amount(off, key, 4) == 0 < amount(reference, key, 4)
    for key in (other.available, ac.elongation.recycle.total):
        assert amount(off, key, 4) == pytest.approx(amount(reference, key, 4))
    assert amount(off, other.export.total, 4) > amount(reference, other.export.total, 4)


def test_closed_chromatin_keeps_both_loci_shut() -> None:
    off = settled(sc.expanded.with_parameters({ac.opening.activity: 0 / (U * T)}, label="No opening"))
    for gene in (actb, aldh2):
        assert amount(off, gene.available, 4) == 0


def test_productive_occupancy_without_completions() -> None:
    off = settled(sc.expanded.with_parameters({ac.elongation.turnover: 0 / T}, label="No turnover"))
    assert amount(off, ac.productive, 4) > 0
    assert amount(off, ac.elongation.recycle.total, 4) == 0
    for gene in (actb, aldh2):
        assert amount(off, gene.available, 4) > 0
        assert amount(off, gene.transcribe.total, 4) == 0


def test_maturation_and_export_can_stall_separately() -> None:
    held = settled(sc.expanded.with_parameters(
        {actb.maturation: 0 / T, aldh2.transport: 0 / T}, label="Different nuclear delays",
    ))
    assert amount(held, actb.precursor, 4) > 0 == amount(held, actb.mature, 4)
    assert amount(held, aldh2.mature, 4) > 0
    for gene in (actb, aldh2):
        assert amount(held, gene.export.total, 4) == 0

"""Trace two synthetic nuclear cohorts through the actual export flows."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import l08_export as ex, translation as tr
from runs.contributions.transcription import actb, aldh2
from tests.test_shared_cell import amount, settled


cohort = sc.expanded.changing(
    {actb.mature: 3 * U, aldh2.mature: 1 * U}, label="Unequal nuclear cohorts",
).with_parameters({ac.pausing.loading: 0 / T}, label="No incoming Pol II")


@pytest.fixture(scope="module")
def reused():
    return settled(cohort)


def test_recycling_supports_repeated_export_and_translation(reused):
    once = settled(cohort.with_parameters({ex.carriers.recycling: 0 / T}, label="One trip"))
    for result in (reused, once):
        for t in (1, 2, 4):
            sent = 0.0
            for gene, initial, decay in ((actb, 3, tr.actb_decay), (aldh2, 1, tr.aldh2_decay)):
                exported = amount(result, gene.export.total, t)
                assert amount(result, gene.mature, t) + exported == pytest.approx(initial)
                assert amount(result, gene.cytosolic, t) + amount(
                    result, decay.inactivate.total, t
                ) == pytest.approx(exported)
                sent += exported
            assert amount(result, ex.carriers.depart.total, t) == pytest.approx(sent)
            assert amount(result, ex.returning, t) + amount(
                result, ex.carriers.recycle.total, t
            ) == pytest.approx(sent)
    trips = ex.carriers.depart.total
    assert amount(reused, trips, 4) > 1 >= amount(once, trips, 4)
    for gene in (tr.actb, tr.aldh2):
        made = gene.complete.extent
        assert amount(reused, made, 4) > amount(once, made, 4) > 0


def test_stalled_cargo_releases_capacity_for_other_message(reused):
    held = settled(cohort.with_parameters({actb.transport: 0 / T}, label="Hold nuclear ACTB"))
    assert amount(held, actb.export.total, 4) == amount(held, tr.actb.complete.extent, 4) == 0
    assert amount(held, aldh2.export.total, 4) > amount(reused, aldh2.export.total, 4)
    assert amount(held, ex.carriers.depart.total, 4) == pytest.approx(
        amount(held, aldh2.export.total, 4)
    )

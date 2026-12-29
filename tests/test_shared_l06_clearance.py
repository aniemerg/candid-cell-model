"""Follow extracted stalled chains through finite proteasomal processing."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import l06_clearance as pc, l06_rqc as qc, translation as tr
from tests.test_shared_cell import amount, settled


def test_turnover_reuses_slots_and_reduces_waiting_chains():
    cohort = sc.expanded.changing(
        {tr.aldh2_engaged: 1 * U, tr.free: 0 * U}, label="Already engaged on ALDH2",
    ).with_parameters(
        {ac.pausing.loading: 0 / T, qc.aldh2_stall.hazard: 1 / T},
        label="Illustrative stalls with no new transcription",
    )
    active = settled(cohort)
    blocked = settled(cohort.with_parameters(
        {pc.clearance.turnover: 0 / T}, label="Capture without degradation",
    ))
    degraded = pc.clearance.degrade.total
    released = qc.release.extract.extent
    for result in (active, blocked):
        for t in (0, 1, 2, 4):
            bound = amount(result, pc.processing, t)
            assert bound + amount(result, pc.available, t) == pytest.approx(0.1)
            captured = amount(result, pc.clearance.capture.extent, t)
            assert captured == pytest.approx(bound + amount(result, degraded, t))
            assert captured + amount(result, qc.extracted, t) == pytest.approx(
                amount(result, released, t)
            )
    assert amount(active, released, 4) == pytest.approx(amount(blocked, released, 4))
    assert amount(active, degraded, 4) > 0 == amount(blocked, degraded, 4)
    assert amount(blocked, qc.extracted, 4) > amount(active, qc.extracted, 4) > 0

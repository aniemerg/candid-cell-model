import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import l06_rqc as qc, l06_splitting as sp, translation as tr
from tests.test_shared_cell import amount, settled


def test_tagged_ribosomes_need_splitting_before_slot_use():
    # Move the initial unit into a defined stalled cohort, with no new starts.
    pulse = sc.expanded.changing(
        {tr.free: 0 * U, sp.stalled: 1 * U}, label="Stalled cohort",
    ).with_parameters(
        {ac.pausing.loading: 0 / T, tr.access.ceiling: 0 / T}, label="No initiation",
    )
    normal = settled(pulse)
    held = settled(pulse.with_parameters({sp.rqt.dissociation: 0 / T}, label="No splitting"))
    assert amount(held, sp.tagged, 4) > amount(normal, sp.tagged, 4) > 0
    assert amount(held, qc.release.bind.extent, 4) == 0 < amount(normal, qc.release.bind.extent, 4)
    assert amount(held, tr.free, 4) == 0 < amount(normal, tr.free, 4)
    for result in (normal, held):
        for t in (1, 4):
            marked = amount(result, sp.rqt.mark.total, t)
            split = amount(result, sp.rqt.split.total, t)
            assert marked == pytest.approx(split + amount(result, sp.tagged, t))
            stocks = (sp.stalled, sp.tagged, qc.waiting, qc.occupied, tr.free)
            assert sum(amount(result, s, t) for s in stocks) == pytest.approx(1)

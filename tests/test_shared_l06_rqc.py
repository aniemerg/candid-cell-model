import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l06_rqc as qc, translation as tr
from runs.contributions.l06_splitting import stalled, tagged
from tests.test_shared_cell import amount, settled


def test_explicit_stalls_limit_reuse_by_other_message():
    cohort = sc.expanded.changing(
        {ex.actb_mrna: 1 * U, ex.aldh2_mrna: 1 * U}, label="Two templates",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    normal = settled(cohort)
    challenge = cohort.with_parameters({qc.actb_stall.hazard: 2 / T}, label="ACTB stalls")
    rescued = settled(challenge)
    trapped = settled(challenge.with_parameters({qc.release.turnover: 0 / T}, label="No release"))
    assert amount(normal, tr.actb_engaged, 1) > 0
    assert amount(normal, qc.release.bind.extent, 4) == 0
    assert amount(trapped, qc.release.extract.extent, 4) == 0
    assert amount(rescued, qc.release.extract.extent, 4) > 0.1
    other = tr.aldh2.complete.extent
    assert amount(normal, other, 4) > amount(rescued, other, 4) > amount(trapped, other, 4)
    for result in (normal, rescued, trapped):
        for t in (1, 2, 4):
            def read(item):
                return amount(result, item, t)

            assert read(qc.aldh2_stall.divert.total) == 0
            diverted = read(qc.actb_stall.divert.total)
            assert read(tr.actb.initiate.total) == pytest.approx(
                read(tr.actb_engaged) + read(tr.actb.complete.extent) + diverted
            )
            held = read(stalled) + read(tagged) + read(qc.waiting) + read(qc.occupied)
            assert held + read(qc.release.extract.extent) == pytest.approx(diverted)
            assert read(qc.available) + read(qc.occupied) == pytest.approx(0.1)
            assert read(tr.free) + read(tr.actb_engaged) + read(tr.aldh2_engaged) + held == pytest.approx(1)

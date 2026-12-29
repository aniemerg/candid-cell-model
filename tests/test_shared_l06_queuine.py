import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l06_queuine as q, translation as tr
from runs.contributions.l06_eef2 import bound
from tests.test_shared_cell import amount, settled


def test_modified_trna_shortens_wait_for_shared_ribosomes():
    pulse = sc.expanded.changing(
        {tr.free: 0 * U, q.engaged: 1 * U, ex.aldh2_mrna: 1 * U},
        label="One pre-engaged cohort and an ALDH2 template",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new transcripts")
    active = settled(pulse)
    depleted = settled(pulse.changing({q.tgt: 0 * U}, label="No active heterodimer"))
    assert amount(active, q.q34, 4) > 0 == amount(depleted, q.q34, 4)
    assert amount(active, q.product, 4) > amount(depleted, q.product, 4) > 0
    made = tr.aldh2.complete.extent
    assert amount(active, made, 4) > amount(depleted, made, 4) > 0
    for result in (active, depleted):
        for t in (1, 4):
            modified = amount(result, q.q34, t)
            assert modified + amount(result, q.g34, t) == pytest.approx(1)
            assert modified + amount(result, q.queuine, t) == pytest.approx(0.5)
            assert modified == pytest.approx(amount(result, q.guanine, t))
            assert amount(result, q.tgt, t) == amount(result, q.tgt, 0)
            stocks = (q.engaged, q.ready, bound, tr.free, tr.aldh2_engaged)
            assert sum(amount(result, s, t) for s in stocks) == pytest.approx(1)

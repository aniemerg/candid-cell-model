import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l06_eef2 as ef, l06_queuine as q, translation as tr
from tests.test_shared_cell import amount, settled


def test_factor_reuse_releases_ribosomes_for_actb():
    pulse = sc.expanded.changing(
        {tr.free: 0 * U, q.engaged: 1 * U, ex.actb_mrna: 1 * U},
        label="Ribosomes decoding before ACTB initiation",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    full = settled(pulse)
    low = settled(pulse.changing({ef.active: 0.05 * U}, label="Less initial active eEF2"))
    assert amount(full, q.ready, 4) < amount(low, q.ready, 4)
    assert amount(full, q.product, 4) > amount(low, q.product, 4) > 0
    made = tr.actb.complete.extent
    assert amount(full, made, 4) > amount(low, made, 4) > 0
    for result in (full, low):
        for t in (1, 4):
            formed = amount(result, ef.supply.produce.total, t)
            lost = amount(result, ef.loss.degrade.total, t)
            total = amount(result, ef.active, t) + amount(result, ef.bound, t)
            assert total == pytest.approx(amount(result, ef.active, 0) + formed - lost)
            stocks = (q.engaged, q.ready, ef.bound, tr.free, tr.actb_engaged)
            assert sum(amount(result, s, t) for s in stocks) == pytest.approx(1)

import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l05_cap as c, translation as tr
from tests.test_shared_cell import amount, settled


def test_repressing_map1b_frees_capacity_for_actb():
    plan = sc.expanded.changing(
        {ex.actb_mrna: 1 * U, c.cap: 1 * U}, label="Supply ACTB and capped MAP1B",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new Pol II loading")
    both = settled(plan)
    alone = settled(plan.changing({c.repressor: 0 * U}, label="Only eIF4G"))
    for result, supply in ((both, 1), (alone, 0)):
        for t in (0, 1, 2, 4):
            on, off = amount(result, c.licensed, t), amount(result, c.blocked, t)
            assert on + off + amount(result, c.cap, t) == pytest.approx(1)
            assert on + amount(result, c.scaffold, t) == pytest.approx(1)
            assert off + amount(result, c.repressor, t) == pytest.approx(supply)
            pools = (tr.free, tr.actb_engaged, tr.aldh2_engaged, c.engaged)
            assert sum(amount(result, item, t) for item in pools) == pytest.approx(1)
    assert 0 < amount(both, c.licensed, 4) < amount(alone, c.licensed, 4)
    assert 0 < amount(both, c.product, 4) < amount(alone, c.product, 4)
    made = tr.actb.complete.extent
    assert amount(both, made, 4) > amount(alone, made, 4) > 0

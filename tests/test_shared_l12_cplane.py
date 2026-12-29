import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l12_cplane as c
from tests.test_shared_cell import amount, settled


def test_basal_access_limits_peripheral_ift_a():
    plan = sc.expanded.changing(
        {d.filament: 1 * U, c.mobile: 1 * U, c.available: 1 * U}, label="Ciliated context",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    normal = settled(plan)
    slow = settled(plan.with_parameters({c.position.positioning: 0.2 / (U * T)}, label="Slow docking"))
    absent = settled(plan.changing({d.filament: 0 * U}, label="No initial tracks"))
    for item in (c.basal, c.localized):
        assert amount(normal, item, 4) > amount(slow, item, 4) > amount(absent, item, 4)
    assert amount(normal, c.recruit.unload.total, 4) > 0
    for result in (normal, slow, absent):
        for t in (0, 1, 2, 4):
            assert amount(result, c.mobile, t) + amount(result, c.basal, t) == pytest.approx(1)
            recruited = amount(result, c.localized, t)
            assert amount(result, c.available, t) + recruited == pytest.approx(1)
            assert recruited == pytest.approx(
                amount(result, c.recruit.load.total, t) - amount(result, c.recruit.unload.total, t)
            )

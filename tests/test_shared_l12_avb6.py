import pytest

from cellmodel import T
from runs import shared_cell as sc
from runs.contributions import l11_dab2 as adaptor, l12_avb6 as receptor
from tests.test_shared_cell import amount, settled


def test_receptor_redistribution_leaves_matrix_sites_available():
    plan = sc.expanded
    normal = settled(plan)
    idle = settled(plan.with_parameters({adaptor.exchange.recruitment: 0 / T}, label="No pit proxy"))
    trapped = settled(plan.with_parameters({receptor.traffic.recycling: 0 / T}, label="No return"))
    assert amount(idle, receptor.bound, 4) == pytest.approx(0.5)
    assert 0 < amount(trapped, receptor.bound, 4) < amount(normal, receptor.bound, 4) < 0.5
    assert amount(normal, receptor.traffic.restore.total, 4) > 0
    for result in (normal, idle, trapped):
        for t in (0, 1, 2, 4):
            engaged = amount(result, receptor.bound, t)
            inside = amount(result, receptor.inside, t)
            assert engaged + amount(result, receptor.vacant, t) == pytest.approx(1)
            assert engaged + inside + amount(result, receptor.exposed, t) == pytest.approx(1)
            assert inside == pytest.approx(
                amount(result, receptor.traffic.internalize.total, t)
                - amount(result, receptor.traffic.restore.total, t)
            )

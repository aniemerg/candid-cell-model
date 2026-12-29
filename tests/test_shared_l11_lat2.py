import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l11_copii as c, l11_lat2 as a
from tests.test_shared_cell import amount, settled


def test_countertransport_frees_engaged_ribosomes_and_feeds_copii():
    plan = sc.expanded.changing({a.message: 1 * U}, label="Surface protein demand")
    normal = settled(plan)
    empty = settled(plan.changing({a.alanine: 0 * U}, label="No counter-substrate"))
    assert amount(normal, a.transport.outward.extent, 4) > 0
    assert amount(normal, c.export.deliver.total, 4) > amount(empty, c.export.deliver.total, 4) == 0
    assert amount(empty, a.engaged, 4) > amount(normal, a.engaged, 4) > 0
    for result, alanine in ((normal, 1), (empty, 0)):
        for t in (0, 1, 2, 4):
            used = amount(result, a.synthesis.complete.extent, t)
            stock = amount(result, a.leucine, t)
            lost = amount(result, a.outside_ala, t)
            assert amount(result, a.carrier, t) == pytest.approx(1)
            assert amount(result, a.alanine, t) + lost == pytest.approx(alanine)
            assert stock + used == pytest.approx(lost)
            assert stock + used + amount(result, a.outside_leu, t) == pytest.approx(1)
            assert used + amount(result, a.engaged, t) == pytest.approx(
                amount(result, a.synthesis.initiate.total, t)
            )

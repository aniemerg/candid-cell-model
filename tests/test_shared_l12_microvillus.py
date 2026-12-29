"""Does residence outside the mobile cortical pool change motor recycling?"""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import l12_microvillus as mv, l12_myo1a as m
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_residence_slows_motor_return_to_the_free_pool() -> None:
    plan = sc.expanded.changing({actb_protein: 1 * U}, label="ACTB preload").with_parameters(
        {ac.pausing.loading: 0 / T}, label="No new loading",
    )
    partitioned = settled(plan)
    mobile = settled(plan.with_parameters({mv.residence.entry: 0 / T}, label="No projections"))
    assert amount(partitioned, mv.residence.leave.total, 4) > 0
    assert amount(mobile, mv.resident, 4) == 0
    for item in (m.cortical, m.exchange.release.total, m.free):
        assert amount(partitioned, item, 4) < amount(mobile, item, 4)
    for result in (partitioned, mobile):
        for t in (0, 1, 2, 4):
            retained = amount(result, mv.resident, t)
            assert retained == pytest.approx(
                amount(result, mv.residence.enter.total, t)
                - amount(result, mv.residence.leave.total, t)
            )
            assert retained + amount(result, m.cortical, t) + amount(result, m.free, t) == pytest.approx(1)

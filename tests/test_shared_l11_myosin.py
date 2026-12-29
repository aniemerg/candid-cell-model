"""Only preloaded actin is needed to observe the track dependence."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l11_myosin as v
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_filament_turnover_changes_vesicle_distribution():
    plan = sc.expanded.changing({actb_protein: 1 * U}, label="Preload ACTB").with_parameters(
        {ac.pausing.loading: 0 / T}, label="No new loading",
    )
    normal = settled(plan)
    stable = settled(plan.with_parameters({d.turnover.stimulus: 0 / T}, label="Basal loss"))
    blocked = settled(plan.with_parameters({d.growth.addition: 0 / T}, label="No tracks"))
    assert amount(stable, d.filament, 4) > amount(normal, d.filament, 4) > 0
    assert amount(stable, v.internal, 4) > amount(normal, v.internal, 4) > 0
    assert amount(normal, v.traffic.recycle.total, 4) > 0
    assert amount(blocked, v.traffic.inward.total, 4) == 0
    for result in (normal, stable, blocked):
        for t in (0, 1, 2, 4):
            inside = amount(result, v.internal, t)
            assert inside + amount(result, v.membrane, t) == pytest.approx(1)
            assert inside == pytest.approx(
                amount(result, v.traffic.inward.total, t) - amount(result, v.traffic.recycle.total, t)
            )

"""Track a defined multipass message cohort alongside ACTB."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l02_bos as b, translation as tr
from tests.test_shared_cell import amount, settled


def test_ribosome_competition_and_bos_assisted_delivery() -> None:
    plan = sc.expanded.changing({ex.actb_mrna: 1 * U}, label="ACTB").with_parameters(
        {ac.pausing.loading: 0 / T}, label="No new messages",
    )
    pulse = plan.changing({b.message: 1 * U}, label="Include multipass cohort")
    alone = settled(plan)
    both = settled(pulse)
    limited = settled(pulse.changing({b.available: 0.1 * U}, label="Fewer docking sets"))
    delivered = b.routing.assisted.extent
    bypass = b.routing.unassisted.total
    assert 0 < amount(both, tr.actb.complete.extent, 4) < amount(alone, tr.actb.complete.extent, 4)
    assert 0 < amount(limited, delivered, 4) < amount(both, delivered, 4)
    assert amount(limited, bypass, 4) > amount(both, bypass, 4)
    for result, capacity in ((both, 1), (limited, 0.1)):
        for t in (0, 1, 2, 4):
            bound = amount(result, b.docked, t)
            engaged = bound + amount(result, b.targeted, t)
            completed = amount(result, delivered, t) + amount(result, bypass, t)
            assert bound + amount(result, b.available, t) == pytest.approx(capacity)
            assert engaged + completed == pytest.approx(amount(result, b.routing.initiate.total, t))
            assert engaged + amount(result, tr.actb_engaged, t) + amount(result, tr.free, t) == pytest.approx(1)

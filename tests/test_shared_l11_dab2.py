"""Hold ACTB input fixed and compare inward traffic with and without pit recruitment."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l11_dab2 as a, l11_myosin as v
from tests.test_shared_cell import amount, settled


def test_recruited_adaptor_enhances_inward_traffic():
    plan = sc.expanded.changing({d.filament: 1 * U}, label="Preload tracks").with_parameters(
        {ac.pausing.loading: 0 / T}, label="No new loading",
    )
    recruited = settled(plan)
    basal = settled(plan.with_parameters({a.exchange.recruitment: 0 / T}, label="No recruitment"))
    assert amount(recruited, a.pit, 4) > amount(basal, a.pit, 4) == 0
    assert amount(recruited, d.filament, 4) == pytest.approx(amount(basal, d.filament, 4))
    inward = v.traffic.inward.total
    assert amount(recruited, inward, 4) > amount(basal, inward, 4) > 0
    assert amount(recruited, v.internal, 4) > amount(basal, v.internal, 4)
    for result in (recruited, basal):
        for t in (0, 1, 2, 4):
            assert amount(result, a.pit, t) + amount(result, a.free, t) == pytest.approx(1)
            assert amount(result, v.internal, t) + amount(result, v.membrane, t) == pytest.approx(1)

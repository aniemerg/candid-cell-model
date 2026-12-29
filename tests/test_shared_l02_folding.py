import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import destinations as d, l02_folding as f, translation as tr
from tests.test_shared_cell import amount, settled


def test_chaperones_delay_growth_and_return_actin():
    plan = sc.expanded.changing({tr.actb_engaged: 1 * U, tr.free: 0 * U}, label="Committed ACTB").with_parameters(
        {ac.pausing.loading: 0 / T}, label="No further loading",
    )
    handled = settled(plan)
    direct = settled(plan.with_parameters({f.handling.capture: 0 / (U * U * T)}, label="Bypass"))
    stalled = settled(plan.with_parameters({f.handling.release: 0 / T}, label="Hold clients"))
    assert amount(handled, f.handling.finish.extent, 4) > 0
    assert amount(stalled, f.on_cct, 4) > amount(handled, f.on_cct, 4) > 0
    growth = d.growth.incorporate.total
    assert amount(direct, growth, 4) > amount(handled, growth, 4) > amount(stalled, growth, 4)
    for result in (handled, direct, stalled):
        for t in (0, 1, 2, 4):
            loaded = amount(result, f.on_pfd, t)
            bound = amount(result, f.on_cct, t)
            assert loaded + amount(result, f.pfd, t) == pytest.approx(0.5)
            assert bound + amount(result, f.cct, t) == pytest.approx(0.4)
            made = amount(result, tr.actb.complete.extent, t)
            available = amount(result, ex.actb_protein, t) + amount(result, d.filament, t)
            assert available + loaded + bound == pytest.approx(made)

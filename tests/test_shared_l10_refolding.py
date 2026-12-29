"""Two ATP demands compete even with matrix ATP available."""

import pytest

from cellmodel import T, U
from runs.contributions.l10_exchange import adp_c, atp_c, pump
from runs.contributions.l10_refolding import refolding, restored, unfolded
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_refolding_competes_with_pump():
    both = settled(expanded)
    pump_only = settled(expanded.with_parameters(
        {refolding.activity: 0 / (U * T)}, label="No HSPA8 activity",
    ))
    folding_only = settled(expanded.with_parameters(
        {pump.turnover: 0 / T}, label="No pumping",
    ))
    pumped = pump.hydrolyze.total
    assert amount(pump_only, restored, 4) == amount(folding_only, pumped, 4) == 0
    assert 0 < amount(both, pumped, 4) < amount(pump_only, pumped, 4)
    assert 0 < amount(both, restored, 4) < amount(folding_only, restored, 4)
    for result in (both, pump_only, folding_only):
        for t in (0, 1, 2, 4):
            recovered = amount(result, restored, t)
            assert recovered == pytest.approx(amount(result, refolding.recover.extent, t))
            assert recovered + amount(result, unfolded, t) == pytest.approx(2)
            assert amount(result, atp_c, t) + amount(result, adp_c, t) == pytest.approx(3)

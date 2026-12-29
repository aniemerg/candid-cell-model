"""Does loss of assembled ALDH2 reduce conversion of a finite pulse?"""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l03_oxidation as ox, l03_turnover as turnover
from tests.test_shared_cell import amount, settled


def test_tetramer_retirement_limits_oxidation() -> None:
    pulse = sc.expanded.changing({d.tetramer: 1 * U}, label="Assembled pulse").with_parameters(
        {d.transport.uptake: 0 / T}, label="No further import",
    )
    preserved = settled(pulse)
    depleted = settled(pulse.with_parameters(
        {turnover.clearance.loss: 0.5 / T}, label="Retire assembled enzyme",
    ))
    assert amount(preserved, d.tetramer, 4) > amount(depleted, d.tetramer, 4)
    assert 1 > amount(preserved, ox.carboxylate, 4) > amount(depleted, ox.carboxylate, 4) > 0
    for result in (preserved, depleted):
        for t in (0, 1, 2, 4):
            converted = amount(result, ox.oxidation.convert.extent, t)
            assert amount(result, ox.carboxylate, t) == pytest.approx(converted)
            assert amount(result, ox.aldehyde, t) + converted == pytest.approx(2)
            assert amount(result, ox.nadh, t) == pytest.approx(converted)
            assert amount(result, ox.nad, t) + converted == pytest.approx(1)
            remaining = 4 * amount(result, d.tetramer, t) + amount(result, d.subunit, t)
            assert remaining + amount(result, turnover.cleared, t) == pytest.approx(4)

"""Distinguish mRAVE supply from its assembly activity at the same ATP pump."""

import pytest

from cellmodel import T, U
from runs.contributions import l10_rave as r
from runs.contributions.l10_exchange import pump
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_existing_rave_delays_decline_in_pumping():
    maintained = settled(expanded)
    residual = settled(expanded.with_parameters(
        {r.supply.rate: 0 * U / T}, label="Existing mRAVE only",
    ))
    inactive = settled(expanded.with_parameters(
        {r.assembly.association: 0 / (U * T)}, label="No V1-VO assembly",
    ))
    for result in (maintained, residual, inactive):
        for t in (0, 1, 2, 4):
            total = amount(result, r.inactive, t) + amount(result, r.assembled, t)
            assert total == pytest.approx(2)
            produced = amount(result, r.supply.produce.total, t)
            lost = amount(result, r.loss.degrade.total, t)
            assert amount(result, r.rave, t) + lost == pytest.approx(1 + produced)
    assert 0 < amount(residual, r.rave, 4) < amount(inactive, r.rave, 4)
    assert amount(maintained, r.assembled, 4) == pytest.approx(1)
    assert 1 > amount(residual, r.assembled, 4) > amount(inactive, r.assembled, 4) > 0
    gross = [r.PROTONS_PER_ATP * amount(x, pump.hydrolyze.total, 4)
             for x in (maintained, residual, inactive)]
    assert gross[0] > gross[1] > gross[2] > 0

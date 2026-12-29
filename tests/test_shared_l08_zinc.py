"""Couple a finite zinc pulse to lysosomal proton recovery and ATP competition."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l08_zinc as z, l10_exchange as e
from tests.test_shared_cell import amount, settled


def test_zinc_exchanges_acid_and_recovery_competes_for_atp():
    pulse = settled(sc.expanded)
    off = settled(sc.expanded.with_parameters(
        {z.antiport.activity: 0 / (U * U * T)}, label="No proton-coupled zinc exchange",
    ))
    for t in (0, 1, 2, 4):
        zinc = amount(pulse, z.antiport.exchange.extent, t)
        rounds = amount(pulse, z.recovery.restore.extent, t)
        assert amount(pulse, z.stored, t) == pytest.approx(zinc)
        assert amount(pulse, z.mobile, t) == pytest.approx(0.25 - zinc)
        lost = 2 * zinc - 10 * rounds
        assert amount(pulse, z.displaced, t) == pytest.approx(lost)
        assert amount(pulse, z.acid, t) == pytest.approx(2 - lost)
        assert amount(pulse, e.atp_c, t) + amount(pulse, e.adp_c, t) == pytest.approx(3)
        for stock in (z.carrier, z.reserve):
            assert amount(pulse, stock, t) == pytest.approx(1)
    assert amount(off, z.stored, 4) == 0 < amount(pulse, z.stored, 4)
    assert amount(off, z.recovery.restore.extent, 4) == 0 < amount(pulse, z.recovery.restore.extent, 4)
    work = e.pump.hydrolyze.total
    assert amount(pulse, work, 4) < amount(off, work, 4)

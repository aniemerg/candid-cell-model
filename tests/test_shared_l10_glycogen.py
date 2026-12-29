import pytest

from cellmodel import T, U
from runs.contributions import l02_glycan as g, l10_glycogen as p, l10_exchange as e
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_complex_replacement_drives_udp_recharge_at_pump_expense():
    pulse = expanded.changing({p.udp_glucose: 1 * U}, label="UDP-glucose pulse")
    maintained = settled(pulse)
    residual = settled(pulse.with_parameters({p.supply.rate: 0 * U / T}, label="No assembly"))
    assert amount(maintained, p.udp_glucose, 4) < amount(residual, p.udp_glucose, 4) < 1
    assert amount(maintained, g.utp, 4) > amount(residual, g.utp, 4) > 0
    work = e.pump.hydrolyze.total
    assert amount(maintained, work, 4) < amount(residual, work, 4)
    for result in (maintained, residual):
        for t in (0, 1, 4):
            donor = amount(result, p.udp_glucose, t)
            assert donor + amount(result, p.glycogen, t) == pytest.approx(1)
            assert donor + amount(result, g.udp, t) + amount(result, g.utp, t) == pytest.approx(1)
            made = amount(result, p.supply.produce.total, t)
            lost = amount(result, p.loss.degrade.total, t)
            assert amount(result, p.complex_gys1, t) == pytest.approx(1 + made - lost)

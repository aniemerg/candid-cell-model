import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l09_turnover as p, l09_ferritin as f
from tests.test_shared_cell import amount, settled


def test_recovered_iron_limits_further_recovery_through_receptor_loss():
    pulse = sc.expanded.changing({f.cages: 1 * U}, label="Ferritin pulse")
    normal = settled(pulse)
    absent = settled(pulse.changing({f.ligase: 0 * U}, label="No active HERC2"))
    assert amount(absent, f.iron, 4) > amount(normal, f.iron, 4) > 0
    assert amount(normal, p.free, 4) < amount(absent, p.free, 4)
    assert amount(normal, f.products, 4) > amount(absent, f.products, 4) == 0
    for result in (normal, absent):
        for t in (0, 1, 2, 4):
            recovered = amount(result, f.recovery.recover.extent, t)
            assert amount(result, f.iron, t) == pytest.approx(recovered)
            assert amount(result, f.cages, t) + recovered == pytest.approx(1)
            intact = amount(result, f.receptor, t)
            diverted = sum(amount(result, s, t) for s in (f.tagged, f.occupied, f.products))
            assert intact + diverted + 2 * recovered == pytest.approx(2)
            assert amount(result, p.free, t) + amount(result, f.occupied, t) == pytest.approx(0.5)

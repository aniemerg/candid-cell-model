import pytest

from cellmodel import T, U
from runs.contributions import l04_u46 as p, transcription as tx
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_pairing_limits_tri_particle_delivery_and_releases_sart3():
    pulse = expanded.changing({tx.actb.precursor: 1 * U}, label="ACTB precursor pulse")
    normal = settled(pulse)
    slow = settled(pulse.with_parameters({p.pairing.annealing: 0.2 / (U * T)}, label="Slow pairing"))
    assert amount(normal, p.demand.use.extent, 4) > amount(slow, p.demand.use.extent, 4) > 0
    assert amount(normal, p.u5, 1) < amount(slow, p.u5, 1)
    for result in (normal, slow):
        for t in (1, 4):
            for stocks in (
                (p.sart3, p.carried, p.pair), (p.u6, p.carried, p.pair, p.tri, p.pre_b),
                (p.u4, p.pair, p.tri, p.pre_b), (p.u5, p.tri, p.pre_b),
            ):
                assert sum(amount(result, stock, t) for stock in stocks) == pytest.approx(1)
            assert amount(result, p.tri, t) == pytest.approx(
                amount(result, p.assembly.join.extent, t) - amount(result, p.demand.use.extent, t)
            )

            assert amount(result, p.pre_b, t) == pytest.approx(
                amount(result, p.demand.use.extent, t) - amount(result, p.recovery.release.extent, t)
            )


def test_finite_u5_limits_pre_b_and_delays_sart3_return():
    plan = expanded.changing({tx.aldh2.precursor: 1 * U}, label="ALDH2 precursor pulse")
    full = settled(plan)
    limited = settled(plan.changing({p.u5: 0.2 * U}, label="Smaller U5 cohort"))
    assert amount(full, p.pre_b, 4) > amount(limited, p.pre_b, 4) > 0
    assert amount(full, p.pair, 4) < amount(limited, p.pair, 4)
    assert amount(full, p.recovery.release.extent, 4) > amount(limited, p.recovery.release.extent, 4)
    for t in (1, 4):
        total = sum(amount(limited, s, t) for s in (p.u5, p.tri, p.pre_b))
        assert total == pytest.approx(0.2)

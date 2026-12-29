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
                (p.sart3, p.carried, p.pair), (p.u6, p.carried, p.pair, p.tri),
                (p.u4, p.pair, p.tri), (p.u5, p.tri),
            ):
                assert sum(amount(result, stock, t) for stock in stocks) == pytest.approx(1)
            assert amount(result, p.tri, t) == pytest.approx(
                amount(result, p.assembly.join.extent, t) - amount(result, p.demand.use.extent, t)
            )

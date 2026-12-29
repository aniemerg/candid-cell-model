"""Follow a retrieval pulse through coat reuse, fusion and NSF demand."""

import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l08_ap5 as ap
from runs.contributions.l10_exchange import atp_c, adp_c, pump
from tests.test_shared_cell import amount, settled


def test_coat_reuse_increases_retrieval_and_draws_shared_atp():
    pulse = sc.expanded.changing({ap.membrane: 1 * U}, label="Late endosomal pulse")
    normal = settled(pulse)
    residual = settled(pulse.changing({ap.coat: 0 * U}, label="Independent return only"))
    assert amount(normal, ap.sorting.uncoat.extent, 4) > 0.25
    for stock in (ap.arrived, ap.reuse.reset.extent):
        assert amount(normal, stock, 4) > amount(residual, stock, 4) > 0
    assert amount(normal, pump.hydrolyze.total, 4) < amount(residual, pump.hydrolyze.total, 4)
    for result, capacity in ((normal, 0.25), (residual, 0)):
        for t in (0, 1, 2, 4):
            assert amount(result, ap.coat, t) + amount(result, ap.budding, t) == pytest.approx(capacity)
            pools = (ap.membrane, ap.budding, ap.mobile, ap.arrived)
            assert sum(amount(result, p, t) for p in pools) == pytest.approx(1)
            cis = amount(result, ap.cis, t)
            assert amount(result, ap.ready, t) + cis == pytest.approx(0.25)
            assert amount(result, ap.arrived, t) == pytest.approx(
                cis + amount(result, ap.reuse.reset.extent, t)
            )
            assert amount(result, atp_c, t) + amount(result, adp_c, t) == pytest.approx(3)

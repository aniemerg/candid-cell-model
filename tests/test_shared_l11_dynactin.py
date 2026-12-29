"""Dynactin recruitment competes indirectly with NSF through shared ATP."""

import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l11_dynactin as d, l11_cog as golgi
from runs.contributions.l10_exchange import atp_c, adp_c
from tests.test_shared_cell import amount, settled


def test_tripartite_motor_supplies_transport_and_competes_for_atp():
    normal = settled(sc.expanded)
    sparse = settled(sc.expanded.changing({d.dynactin: 0.1 * U}, label="Less dynactin"))
    missing = settled(sc.expanded.changing({d.bicd2: 0 * U}, label="No BICD2"))
    assert amount(normal, d.active, 1) > amount(sparse, d.active, 1) > 0
    assert amount(normal, d.delivered, 4) > amount(sparse, d.delivered, 4) > 0
    assert amount(missing, d.delivered, 4) == amount(missing, d.active, 4) == 0
    reset = golgi.reuse.reset.extent
    assert amount(missing, reset, 4) > amount(normal, reset, 4) > 0
    for result in (normal, sparse, missing):
        for t in (0, 1, 2, 4):
            for free in (d.dynein, d.dynactin, d.bicd2):
                assert amount(result, free, t) + amount(result, d.active, t) == pytest.approx(
                    amount(result, free, 0)
                )
            delivered = amount(result, d.delivered, t)
            assert delivered + amount(result, d.waiting, t) == pytest.approx(1)
            assert delivered == pytest.approx(amount(result, d.transport.carry.extent, t))
            assert amount(result, atp_c, t) + amount(result, adp_c, t) == pytest.approx(3)

"""Separate initial COG capture from ATP-dependent reuse of fusion machinery."""

import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l11_cog as g
from runs.contributions.l10_exchange import atp_c, adp_c, pump
from tests.test_shared_cell import amount, settled


def test_cog_supplies_fusion_and_nsf_releases_spent_snares():
    normal = settled(sc.expanded)
    scarce = settled(sc.expanded.changing({g.cog: 0.05 * U}, label="Fewer COG sites"))
    single = settled(sc.expanded.changing({g.nsf: 0 * U}, label="No active NSF"))
    assert amount(scarce, g.mobile, 1) > amount(normal, g.mobile, 1)
    assert amount(scarce, g.held, 1) < amount(normal, g.held, 1)
    assert amount(scarce, g.delivered, 4) < amount(normal, g.delivered, 4)
    assert amount(single, g.delivered, 4) <= 0.25 < amount(normal, g.delivered, 4)
    assert amount(single, pump.hydrolyze.total, 4) > amount(normal, pump.hydrolyze.total, 4)
    for result, sites in ((normal, 0.5), (scarce, 0.05), (single, 0.5)):
        for t in (0, 1, 2, 4):
            held = amount(result, g.held, t)
            delivered = amount(result, g.delivered, t)
            cis = amount(result, g.cis, t)
            assert amount(result, g.mobile, t) + held + delivered == pytest.approx(1)
            assert amount(result, g.cog, t) + held == pytest.approx(sites)
            assert amount(result, g.ready, t) + cis == pytest.approx(0.25)
            assert delivered == pytest.approx(cis + amount(result, g.reuse.reset.extent, t))
            assert amount(result, atp_c, t) + amount(result, adp_c, t) == pytest.approx(3)

"""Shared subunit accounting during ACTB synthesis."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import l02_folding as f, l02_paq as p, translation as tr
from tests.test_shared_cell import amount, settled


def test_paqosome_competes_upstream_of_actb_handoff() -> None:
    plan = sc.expanded.changing(
        {tr.actb_engaged: 1 * U, tr.free: 0 * U, p.shared: 1 * U, p.canonical: 1 * U},
        label="Canonical assembly",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No further loading")
    alone = settled(plan)
    both = settled(plan.changing({p.alternative: 1 * U}, label="Both assembly routes"))
    assert amount(both, p.paqosome, 4) > 0
    handoff = f.handling.handoff.extent
    assert 0 < amount(both, handoff, 4) < amount(alone, handoff, 4)
    for result, supply in ((alone, 0), (both, 1)):
        for t in (0, 1, 2, 4):
            new = amount(result, p.assembly.build.extent, t)
            diverted = amount(result, p.paqosome, t)
            assert new + diverted + amount(result, p.shared, t) == pytest.approx(1)
            assert diverted + amount(result, p.alternative, t) == pytest.approx(supply)
            assert new + amount(result, p.canonical, t) == pytest.approx(1)
            total = amount(result, f.pfd, t) + amount(result, f.on_pfd, t)
            assert total == pytest.approx(amount(result, f.pfd, 0) + new)

"""SL1 capacity limits Pol I supply to the 47S precursor pool."""

import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l07_sl1 as r
from tests.test_shared_cell import amount, settled


def test_promoter_clearance_and_pol_i_reuse() -> None:
    full = settled(sc.expanded)
    limited = settled(sc.expanded.changing({r.sl1_ready: 0.2 * U}, label="Fewer SL1 slots"))
    released = r.synthesis.release.extent
    assert amount(full, released, 4) > amount(limited, released, 4) > 0
    assert amount(full, r.pol1_free, 4) < amount(limited, r.pol1_free, 4)
    for result, slots in ((full, 1), (limited, 0.2)):
        for t in (0, 1, 2, 4):
            occupied = amount(result, r.pic, t)
            active = amount(result, r.productive, t)
            assert occupied + amount(result, r.sl1_ready, t) == pytest.approx(slots)
            assert occupied + active + amount(result, r.pol1_free, t) == pytest.approx(1)
            initiated = amount(result, r.synthesis.initiate.extent, t)
            assert initiated == pytest.approx(active + amount(result, released, t))
            assert amount(result, r.pre_rrna, t) <= amount(result, released, t) + 1e-8

"""Compare template exposure while leaving Pol I elongation unchanged."""

import pytest

from cellmodel import T
from runs import shared_cell as sc
from runs.contributions import l05_processome as p, l07_enosc as e, l07_sl1 as r
from runs.contributions.l07_wrapping import breathing, wrapped
from tests.test_shared_cell import amount, settled


def test_exposure_increases_precursor_delivery() -> None:
    def compare(rate):
        return settled(sc.expanded.with_parameters(
            {breathing.rewrap: 1 / T, breathing.unwrap: rate / T}, label="Promoter breathing",
        ))

    slow, fast = compare(0.04), compare(0.2)
    assert amount(slow, wrapped, 4) > amount(fast, wrapped, 4)
    for record in (r.synthesis.release.extent, p.processing.cut.total):
        assert amount(fast, record, 4) > amount(slow, record, 4) > 0
    for result in (slow, fast):
        for t in (0, 1, 2, 4):
            slots = (wrapped, r.sl1_ready, r.pic, e.silent)
            assert sum(amount(result, s, t) for s in slots) == pytest.approx(1)
            hidden = amount(result, breathing.occlude.total, t)
            revealed = amount(result, breathing.expose.total, t)
            assert amount(result, wrapped, t) == pytest.approx(hidden - revealed)

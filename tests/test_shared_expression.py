"""Exercise the whole path without supplying downstream intermediates."""

import pytest

from cellmodel import T, left_edge
from runs import expression, shared_cell as sc
from runs.contributions import destinations as d, transcription as tx, translation as tl
from tests.test_shared_cell import amount


def test_each_locus_supplies_its_own_destination_and_competes_for_capacity() -> None:
    both, actb_closed, aldh2_closed = expression.comparison()
    finer = sc.expanded.solved_by(left_edge(0.005 * T)).execute()
    assert finer.status == 'settled'
    for closed, other_closed, locus, translation, destination in (
        (actb_closed, aldh2_closed, tx.actb, tl.actb, d.filament),
        (aldh2_closed, actb_closed, tx.aldh2, tl.aldh2, d.tetramer),
    ):
        for key in (locus.export.total, translation.complete.extent, destination):
            assert amount(closed, key, 4) == 0
            assert amount(other_closed, key, 4) > amount(both, key, 4) > 0
            # A numerical smoke test for the illustrative time step, not
            # a precision guarantee or a comparison with measured values.
            assert amount(finer, key, 4) == pytest.approx(amount(both, key, 4), rel=0.06)

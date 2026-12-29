"""The pause experiment carries the entire computed state into both branches."""

import pytest

from cellmodel import Approximate, Known, Quantity
from runs import accessibility, methylation, shared_cell as sc
from tests.test_shared_cell import amount


def test_from_the_same_inventory_to_different_accessibility() -> None:
    before, loss, retained = sc.persistence()
    assert before.status == loss.status == retained.status == "settled"
    assert before.run.model is loss.run.model is retained.run.model is sc.expanded.model
    assert set(loss.run.difference(retained.run)) == {methylation.eraser.activity.key}
    assert not sc.expanded.check()
    for key in sc.expanded.start:
        end = before.value(key)
        assert isinstance(end, (Known, Approximate)) and isinstance(end.value, Quantity)
        assert loss.run.start[key] == retained.run.start[key] == end.value
    for result in (loss, retained):
        assert amount(result, sc.mark1.methylate.total, 4) == 0
        assert amount(result, sc.mark2.methylate.total, 4) == 0
        for t in (0, 1, 2, 4):
            sites = sum(amount(result, stock, t) for stock in (sc.unmarked, sc.marked, sc.acetylated))
            assert sites == pytest.approx(4)
    # An effect must travel beyond the original methyl pool in the shared run.
    assert amount(loss, sc.marked, 4) < amount(retained, sc.marked, 4)
    for stock in (sc.acetylated, accessibility.opened, accessibility.productive):
        assert amount(loss, stock, 4) > amount(retained, stock, 4)

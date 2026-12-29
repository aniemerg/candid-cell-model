"""Translation of an imported protein draws on cytosolic ribosomes."""

import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l03_mrps10 as m, translation as tr
from tests.test_shared_cell import amount, settled


def test_mrps10_supply_links_cytosolic_competition_to_matrix_output() -> None:
    plan = sc.expanded
    low = settled(plan.changing({m.message: 0.2 * U}, label="Less MRPS10 message"))
    high = settled(plan.changing({m.message: 1 * U}, label="More MRPS10 message"))
    for stock in (m.small, m.peptide):
        assert 0 < amount(low, stock, 4) < amount(high, stock, 4)
    assert 0 < amount(high, tr.free, 1) < amount(low, tr.free, 1)
    for result in (low, high):
        for t in (0, 1, 2, 4):
            bound = amount(result, m.small, t)
            assert bound + amount(result, m.scaffold, t) == pytest.approx(1)
            made = amount(result, m.supply.complete.extent, t)
            loose = amount(result, m.imported, t) + amount(result, m.precursor, t)
            assert bound + loose == pytest.approx(made)
            assert made + amount(result, m.engaged, t) == pytest.approx(
                amount(result, m.supply.initiate.total, t)
            )

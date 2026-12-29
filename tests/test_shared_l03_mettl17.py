import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import l03_mettl17 as mt, l03_mrps10 as m
from tests.test_shared_cell import amount, settled


def test_factor_release_allows_reuse_and_matrix_translation() -> None:
    pulse = sc.expanded.changing(
        {m.scaffold: 0 * U, mt.immature: 1 * U, m.message: 1 * U},
        label="Move the starting scaffold cohort upstream",
    )
    cycling = settled(pulse)
    trapped = settled(pulse.with_parameters(
        {mt.maturation.completion: 0 / T}, label="No factor release",
    ))
    assert amount(trapped, mt.bound, 4) > amount(cycling, mt.bound, 4) > 0
    assert amount(cycling, mt.maturation.release.extent, 4) > 0.25
    for stock in (m.small, m.peptide):
        assert amount(cycling, stock, 4) > amount(trapped, stock, 4) == 0
    for result in (cycling, trapped):
        for t in (0, 1, 2, 4):
            occupied = amount(result, mt.bound, t)
            finished = amount(result, m.scaffold, t) + amount(result, m.small, t)
            assert occupied + amount(result, mt.factor, t) == pytest.approx(0.25)
            assert occupied + amount(result, mt.immature, t) + finished == pytest.approx(1)

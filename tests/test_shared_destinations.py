"""Follow preloaded material in the expanded cell with new Pol II loading off."""

import pytest

from cellmodel import Run, T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d
from runs.expression_inventory import actb_protein, aldh2_precursor
from tests.test_shared_cell import amount, settled


def preloaded() -> Run:
    return sc.expanded.changing(
        {actb_protein: 1 * U, aldh2_precursor: 4 * U}, label="Track two protein cohorts",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")


def test_released_actin_feeds_back_into_incorporation() -> None:
    plan = preloaded()
    stimulated = settled(plan)
    basal = settled(plan.with_parameters({d.turnover.stimulus: 0 / T}, label="Basal only"))
    blocked = settled(plan.with_parameters({d.growth.addition: 0 / T}, label="No growth"))
    additions = d.growth.incorporate.total
    returns = d.turnover.release.total
    assert amount(blocked, returns, 4) == 0
    assert amount(stimulated, d.active, 4) > amount(stimulated, d.active, 1) > 0
    assert amount(stimulated, returns, 4) > amount(basal, returns, 4) > 0
    assert amount(stimulated, additions, 4) > amount(basal, additions, 4)
    assert amount(stimulated, d.filament, 4) < amount(basal, d.filament, 4)
    for result in (stimulated, basal, blocked):
        for t in (0, 1, 2, 4):
            polymer = amount(result, d.filament, t)
            assert polymer == pytest.approx(amount(result, additions, t) - amount(result, returns, t))
            assert polymer + amount(result, actb_protein, t) == pytest.approx(1)
            assert amount(result, d.active, t) + amount(result, d.resting, t) == pytest.approx(1)


def test_matrix_delivery_supplies_four_subunits_per_complex() -> None:
    plan = preloaded()
    normal = settled(plan)
    stranded = settled(plan.with_parameters({d.transport.uptake: 0 / T}, label="No import"))
    free = settled(plan.with_parameters({d.assembly.conversion: 0 / T}, label="No assembly"))
    assert amount(stranded, d.tetramer, 4) == amount(free, d.tetramer, 4) == 0
    assert amount(normal, d.tetramer, 4) > 0
    assert amount(free, d.subunit, 4) > amount(normal, d.subunit, 4) > 0
    for result in (normal, stranded, free):
        for t in (0, 1, 2, 4):
            imported = amount(result, d.subunit, t) + 4 * amount(result, d.tetramer, t)
            assert imported == pytest.approx(amount(result, d.transport.deliver.total, t))
            assert imported + amount(result, aldh2_precursor, t) == pytest.approx(4)

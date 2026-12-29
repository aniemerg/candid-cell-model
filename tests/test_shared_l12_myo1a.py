"""Follow the same motor cohort as ACTB tracks form and disappear."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions.l12_microvillus import resident
from runs.contributions import destinations as d, l12_myo1a as m
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_tracks_recruit_and_release_a_conserved_motor_pool() -> None:
    plan = sc.expanded.changing({actb_protein: 1 * U}, label="ACTB preload").with_parameters(
        {ac.pausing.loading: 0 / T}, label="No new loading",
    )
    cycling = settled(plan)
    blocked = settled(plan.with_parameters({d.growth.addition: 0 / T}, label="No growth"))
    retained = settled(plan.with_parameters({m.exchange.escape: 0 / T}, label="No release"))
    assert amount(blocked, m.cortical, 4) == 0
    assert amount(retained, m.cortical, 4) > amount(cycling, m.cortical, 4) > 0
    assert amount(cycling, m.exchange.release.total, 4) > 0
    for t in (0, 1, 2, 4):
        assert amount(cycling, d.filament, t) == pytest.approx(amount(retained, d.filament, t))
        for result in (blocked, cycling, retained):
            bound = amount(result, m.cortical, t) + amount(result, resident, t)
            assert bound + amount(result, m.free, t) == pytest.approx(1)
            assert bound == pytest.approx(
                amount(result, m.exchange.recruit.total, t)
                - amount(result, m.exchange.release.total, t)
            )

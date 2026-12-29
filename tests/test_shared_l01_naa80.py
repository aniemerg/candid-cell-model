import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l01_naa80 as n, l12_myo1a as motor
from runs.contributions.translation import actb
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_first_pass_acetylation_changes_tracks_and_motor_recruitment():
    plan = sc.expanded.changing({n.substrate: 1 * U}, label="Processed actin").with_parameters(
        {ac.pausing.loading: 0 / T, d.turnover.basal: 0 / T, d.turnover.stimulus: 0 / T},
        label="Single pass without filament return",
    )
    active = settled(plan)
    bypass = settled(plan.changing({n.enzyme: 0 * U}, label="No active NAA80"))
    assert amount(active, n.coa, 4) > amount(bypass, n.coa, 4) == 0
    assert amount(active, d.filament, 4) > amount(bypass, d.filament, 4)
    recruit = motor.exchange.recruit.total
    assert amount(active, recruit, 4) > amount(bypass, recruit, 4)
    for result in (active, bypass):
        for t in (0, 1, 2, 4):
            used = amount(result, n.processing.modify.extent, t)
            assert amount(result, n.enzyme, t) == (1 if result is active else 0)
            assert amount(result, n.coa, t) == pytest.approx(used)
            assert amount(result, n.donor, t) + used == pytest.approx(1)
            remaining = amount(result, n.substrate, t)
            assert remaining + used + amount(result, n.processing.bypass.total, t) == pytest.approx(1)
            assert remaining + amount(result, d.filament, t) + amount(result, actb_protein, t) == pytest.approx(
                1 + amount(result, actb.complete.extent, t)
            )

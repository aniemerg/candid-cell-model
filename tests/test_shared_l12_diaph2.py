import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l12_diaph2 as f, l12_myo1a as motor
from runs.contributions.l02_folding import on_cct, on_pfd
from runs.contributions.translation import actb
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_active_dimers_supply_motor_tracks_without_spending_formin():
    plan = sc.expanded.changing({f.message: 1 * U, actb_protein: 1 * U}, label="DIAPH2 pulse")
    pulse = settled(plan)
    silent = settled(plan.with_parameters({f.activation.signal: 0 / T}, label="No activation"))
    blocked = settled(plan.with_parameters(
        {f.growth.elongation: 0 / (U * T)}, label="Active dimers without growth",
    ))
    assert amount(silent, f.inactive, 4) > 0
    assert amount(silent, f.active, 4) == amount(blocked, f.growth.add.total, 4) == 0
    assert amount(pulse, f.products, 4) > 0
    assert amount(pulse, f.active, 4) == pytest.approx(amount(blocked, f.active, 4))
    for item in (f.growth.add.total, d.filament, motor.exchange.recruit.total):
        assert amount(pulse, item, 4) > amount(blocked, item, 4)
        assert amount(silent, item, 4) == pytest.approx(amount(blocked, item, 4))
    for result in (pulse, silent, blocked):
        for t in (0, 1, 2, 4):
            subunits = amount(result, f.inactive, t) + 2 * amount(result, f.active, t)
            assert subunits + amount(result, f.products, t) == pytest.approx(
                amount(result, f.supply.complete.extent, t)
            )
            pools = (actb_protein, d.filament, on_pfd, on_cct)
            assert sum(amount(result, stock, t) for stock in pools) == pytest.approx(
                1 + amount(result, actb.complete.extent, t)
            )

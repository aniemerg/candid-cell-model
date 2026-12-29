import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l01_drebrin as db, l12_myo1a as motor
from runs.contributions.translation import actb
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_coated_patches_limit_motor_attachment_and_retain_actin():
    plan = sc.expanded.changing(
        {db.free: 1 * U, d.filament: 2 * U}, label="Drebrin on preloaded tracks",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    coated = settled(plan)
    bare = settled(plan.with_parameters({db.coating.capture: 0 / (U * T)}, label="No binding"))
    assert amount(coated, db.coating.uncover.extent, 4) > 0
    assert amount(coated, d.filament, 1) < amount(bare, d.filament, 1)
    recruitment = motor.exchange.recruit.total
    assert amount(coated, recruitment, 1) < amount(bare, recruitment, 1)
    assert amount(coated, d.turnover.release.total, 4) < amount(bare, d.turnover.release.total, 4)
    for result in (coated, bare):
        for t in (0, 1, 2, 4):
            patches = amount(result, db.coated, t)
            assert patches + amount(result, db.free, t) == pytest.approx(1)
            polymer = amount(result, d.filament, t) + 5 * patches
            assert polymer + amount(result, actb_protein, t) == pytest.approx(
                2 + amount(result, actb.complete.extent, t)
            )

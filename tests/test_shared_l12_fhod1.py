import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l11_myosin as motor, l12_fhod1 as f
from runs.contributions.translation import actb
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_bundles_limit_mobile_tracks_for_vesicle_traffic():
    plan = sc.expanded.changing(
        {d.filament: 1 * U, f.vacant: 1 * U}, label="Supply FHOD1 capacity and polymer",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    active = settled(plan)
    off = settled(plan.with_parameters({f.binding.capture: 0 / (U * T)}, label="No bundling"))
    inward = motor.traffic.inward.total
    assert 0 < amount(active, inward, 4) < amount(off, inward, 4)
    assert amount(active, d.filament, 1) < amount(off, d.filament, 1)
    assert amount(active, f.binding.free.extent, 4) > 0
    for result in (active, off):
        for t in (0, 1, 2, 4):
            held = amount(result, f.bundled, t)
            assert held + amount(result, f.vacant, t) == pytest.approx(1)
            assert held == pytest.approx(
                amount(result, f.binding.bundle.extent, t) - amount(result, f.binding.free.extent, t)
            )
            polymer = held + amount(result, d.filament, t)
            assert polymer + amount(result, actb_protein, t) == pytest.approx(
                1 + amount(result, actb.complete.extent, t)
            )

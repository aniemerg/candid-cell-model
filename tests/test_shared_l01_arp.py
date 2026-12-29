import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l01_arp as a, translation as tr
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_side_recruitment_changes_existing_turnover_without_creating_actin():
    plan = sc.expanded.changing({a.free: 1 * U, actb_protein: 1 * U}, label="Supply Arp2/3")
    plan = plan.with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    active = settled(plan)
    retained = settled(plan.with_parameters({a.binding.dissociation: 0 / T}, label="No release"))
    baseline = settled(plan.changing({a.free: 0 * U}, label="No added complexes"))
    unseeded = settled(plan.with_parameters({d.growth.addition: 0 / T}, label="No initial growth"))
    added = a.branching.addition.total
    assert amount(unseeded, a.bound, 4) == amount(unseeded, added, 4) == 0
    assert amount(active, a.binding.detach.total, 4) > 0
    assert 0 < amount(active, a.bound, 4) < amount(retained, a.bound, 4)
    assert amount(retained, added, 4) > amount(active, added, 4) > amount(baseline, added, 4)
    assert amount(active, d.turnover.release.total, 4) > amount(baseline, d.turnover.release.total, 4)
    for result in (active, retained, unseeded, baseline):
        for t in (0, 1, 2, 4):
            assert amount(result, a.bound, t) + amount(result, a.free, t) == pytest.approx(
                0 if result is baseline else 1
            )
            polymer = amount(result, d.filament, t)
            assert polymer == pytest.approx(
                amount(result, d.growth.incorporate.total, t) + amount(result, added, t)
                - amount(result, d.turnover.release.total, t)
            )
            assert polymer + amount(result, actb_protein, t) == pytest.approx(
                1 + amount(result, tr.actb.complete.extent, t)
            )

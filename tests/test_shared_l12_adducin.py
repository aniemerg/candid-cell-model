import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import destinations as d, l12_adducin as a
from runs.contributions.translation import actb
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_capping_retains_actin_and_reduces_return_to_monomers():
    plan = sc.expanded.changing(
        {d.filament: 1 * U, a.sites: 1 * U, a.available: 1 * U}, label="Supply junction partners",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    capped = settled(plan)
    open_only = settled(plan.with_parameters({a.adducin.capture: 0 / (U * T)}, label="No cap"))
    alone = settled(plan.changing({a.sites: 0 * U}, label="No spectrin"))
    assert amount(alone, a.protected, 4) == amount(open_only, a.protected, 4) == 0
    assert amount(capped, a.protected, 4) > 0
    assert amount(capped, a.sites, 4) < amount(open_only, a.sites, 4)
    returned = d.turnover.release.total
    assert amount(capped, returned, 4) < amount(open_only, returned, 4)
    for result in (capped, open_only, alone):
        for t in (0, 1, 2, 4):
            bound = amount(result, a.protected, t)
            committed = bound + amount(result, a.junction, t)
            assert bound + amount(result, a.available, t) == pytest.approx(1)
            assert committed + amount(result, a.sites, t) == pytest.approx(0 if result is alone else 1)
            assert committed + amount(result, d.filament, t) + amount(result, actb_protein, t) == pytest.approx(
                1 + amount(result, actb.complete.extent, t)
            )

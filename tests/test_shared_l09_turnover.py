import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, translation as tr, l09_turnover as p
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_proteasome_reuse_diverts_monomers_from_filaments():
    plan = sc.expanded.changing({actb_protein: 4 * U}, label="Soluble ACTB").with_parameters(
        {tr.actb.loading: 0 / (U * T), tr.aldh2.loading: 0 / (U * T)}, label="No new chains",
    )
    exposed = plan.with_parameters({p.capture.eligibility: 1 * U / U}, label="Proxy on")
    reference = settled(plan)
    cycling = settled(exposed)
    stalled = settled(exposed.with_parameters({p.process.completion: 0 / T}, label="No release"))
    assert amount(cycling, d.filament, 4) < amount(stalled, d.filament, 4) < amount(reference, d.filament, 4)
    assert amount(cycling, p.actb_products, 4) > 0.5
    assert amount(stalled, p.actb_products, 4) == 0
    for result in (reference, cycling, stalled):
        for t in (0, 1, 2, 4):
            occupied = amount(result, p.actb_bound, t)
            processed = amount(result, p.process.release.extent, t)
            assert amount(result, p.free, t) + occupied == pytest.approx(0.5)
            assert occupied + processed == pytest.approx(amount(result, p.capture.commit.extent, t))
            assert amount(result, p.actb_products, t) == pytest.approx(processed)
            intact = amount(result, actb_protein, t) + amount(result, d.filament, t)
            assert intact + occupied + processed == pytest.approx(4)

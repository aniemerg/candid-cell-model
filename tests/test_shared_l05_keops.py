"""Only the supplied cohort gains the explicit t6A-dependent delivery route."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l05_exchange as fx, l05_keops as k, l05_readiness as rd
from runs.contributions import translation as tr
from tests.test_shared_cell import amount, settled


def test_keops_transfers_donor_and_supports_factor_reuse():
    plan = sc.expanded.changing(
        {k.substrate: 1 * U, rd.waiting: 1 * U, tr.free: 0 * U, ex.actb_mrna: 1 * U},
        label="Added initiator cohort",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="Pre-existing templates only")
    active = settled(plan)
    inactive = settled(plan.with_parameters(
        {k.transfer.efficiency: 0 / (U * U * T)}, label="No transfer",
    ))
    for result in (inactive, active):
        for t in (0, 1, 2, 4):
            changed = amount(result, k.modified, t)
            assert changed + amount(result, k.substrate, t) == pytest.approx(1)
            assert changed + amount(result, k.donor, t) == pytest.approx(1)
            assert changed == pytest.approx(amount(result, k.released, t))
            assert amount(result, k.active, t) == pytest.approx(0.25)
            assert amount(result, fx.ready, t) + amount(result, fx.spent, t) == pytest.approx(0.125)
            pools = (rd.waiting, tr.free, tr.actb_engaged, tr.aldh2_engaged)
            assert sum(amount(result, item, t) for item in pools) == pytest.approx(1)
    assert 0 < amount(active, k.modified, 4) < 1
    assert amount(inactive, k.delivery.deliver.extent, 4) == 0
    assert amount(active, k.delivery.deliver.extent, 4) > 0
    made = tr.actb.complete.extent
    assert amount(active, made, 4) > amount(inactive, made, 4) > 0

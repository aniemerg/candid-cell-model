"""Redistribute the existing ribosomes and vary only eIF2 recycling."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l05_exchange as factors, l05_readiness as rd, translation as tr
from tests.test_shared_cell import amount, settled


def test_reusing_factors_restores_more_capacity_and_increases_translation() -> None:
    fx = factors.exchange
    plan = sc.expanded.changing(
        # A common monomer seed avoids a numerical boundary at zero.
        # Completion extents count only newly translated ACTB.
        {tr.free: 0 * U, rd.waiting: 1 * U, ex.actb_mrna: 1 * U, ex.actb_protein: 0.1 * U},
        label="Waiting ribosomes and one ACTB cohort",
    ).with_parameters(
        {ac.pausing.loading: 0 / T, rd.readiness.recovery: 0 / T},
        label="No new Pol II loading or basal recovery",
    )
    recycled = settled(plan)
    once = settled(plan.with_parameters({fx.recycling: 0 / T}, label="Single use"))
    ribosomes = (rd.waiting, tr.free, tr.actb_engaged, tr.aldh2_engaged)
    for result in (once, recycled):
        for t in (0, 1, 2, 4):
            assert sum(amount(result, stock, t) for stock in ribosomes) == pytest.approx(1)
            assert amount(result, rd.waiting, t) + amount(
                result, fx.recover.extent, t
            ) == pytest.approx(1)
            spent = amount(result, factors.spent, t)
            assert spent + amount(result, factors.ready, t) == pytest.approx(0.125)
            assert spent + amount(result, fx.recharge.total, t) == pytest.approx(
                amount(result, fx.recover.extent, t)
            )
    assert 0 < amount(once, fx.recover.extent, 4) <= 0.125
    assert amount(recycled, fx.recover.extent, 4) > 0.125
    made = tr.actb.complete.extent
    assert amount(recycled, made, 4) > amount(once, made, 4) > 0

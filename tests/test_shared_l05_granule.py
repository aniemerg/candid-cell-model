"""Follow waiting capacity through a finite, reversible G3BP1 contact."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import l05_granule as sg, l05_readiness as rd, translation as tr
from runs.contributions.destinations import tetramer
from tests.test_shared_cell import amount, settled


def test_retention_delays_translation_and_returns_both_partners():
    # Seed downstream pools away from the zero boundary. Count fresh completions only.
    plan = sc.expanded.changing(
        {tr.free: 0 * U, rd.waiting: 1 * U, ex.aldh2_mrna: 1 * U, sg.sites: 0.5 * U,
         tetramer: 0.1 * U},
        label="Waiting with G3BP1 sites",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new Pol II loading")
    bound = settled(plan)
    control = settled(plan.with_parameters(
        {sg.contact.capture: 0 / (U * T)}, label="No retention",
    ))
    for result in (bound, control):
        for t in (0, 1, 2, 4):
            held = amount(result, sg.held, t)
            assert held + amount(result, sg.sites, t) == pytest.approx(0.5)
            stocks = (tr.free, tr.actb_engaged, tr.aldh2_engaged, rd.waiting)
            assert held + sum(amount(result, s, t) for s in stocks) == pytest.approx(1)
            assert held + amount(result, sg.contact.return_to_pool.extent, t) == pytest.approx(
                amount(result, sg.contact.retain.extent, t)
            )
    assert amount(bound, sg.contact.return_to_pool.extent, 4) > 0
    made = tr.aldh2.complete.extent
    assert 0 < amount(bound, made, 4) < amount(control, made, 4)

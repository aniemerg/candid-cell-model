"""Allocate one cytosolic unit across two templates and a waiting state."""

import pytest

from cellmodel import T, U
from runs import accessibility as ac, expression_inventory as ex, shared_cell as sc
from runs.contributions import translation as tr
from runs.contributions.l05_readiness import readiness as gate, waiting
from runs.contributions.destinations import tetramer
from tests.test_shared_cell import amount, settled


def test_reversible_waiting_changes_both_completion_counts():
    # Seed downstream pools away from the zero boundary. Count fresh completions only.
    cohort = sc.expanded.changing(
        {ex.actb_mrna: 1 * U, ex.aldh2_mrna: 1 * U, ex.actb_protein: 0.1 * U, tetramer: 0.1 * U},
        label="Two supplied templates",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    delayed = cohort.with_parameters({gate.withdrawal: 0.6 / T}, label="Lose readiness")
    fast = delayed.with_parameters({gate.recovery: 1.4 / T}, label="Faster return")
    baseline, slow, recovered = map(settled, (cohort, delayed, fast))
    stocks = (tr.free, tr.actb_engaged, tr.aldh2_engaged, waiting)
    for result in (baseline, slow, recovered):
        for t in (0, 1, 2, 4):
            assert sum(amount(result, s, t) for s in stocks) == pytest.approx(1)
    assert amount(slow, gate.lose.total, 4) > amount(slow, gate.regain.total, 4) > 0
    assert amount(slow, waiting, 4) > amount(recovered, waiting, 4) > 0
    for route in (tr.actb, tr.aldh2):
        made = route.complete.extent
        assert 0 < amount(slow, made, 4) < amount(recovered, made, 4) < amount(baseline, made, 4)
